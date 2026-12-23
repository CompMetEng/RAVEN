function repMets=reporterMetabolites(model,genes,genePValues,varargin)
% reporterMetabolites  Identify metabolites around which transcriptional changes occur.
%
% Applies the Reporter Metabolites algorithm, which scores each metabolite
% by the differential expression of the genes around it.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% genes : cell
%     a cell array of gene names (matching model.genes).
% genePValues : double
%     P-values for differential expression of the genes. Values must lie in
%     [0, 1]; NaN values are ignored, any other value raises an error.
%
% Name-Value Arguments
% --------------------
% printResults : logical
%     true to print the top 20 Reporter Metabolites to the screen
%     (default false).
% outputFile : char
%     the results are printed to this file (default none).
% geneFoldChanges : double
%     log-fold changes for the genes. If supplied, Reporter Metabolites are
%     also calculated for the upregulated genes (fold change >= 0) alone and
%     for the downregulated genes (fold change < 0) alone, in addition to
%     the full test (default none).
%
% Returns
% -------
% repMets : struct
%     an array of structures with the following fields:
%
%     - test : a string that describes the genes used to calculate the
%       Reporter Metabolites ("all", "only up", or "only down"). The tests
%       "only up" and "only down" are only calculated if geneFoldChanges is
%       supplied.
%     - mets : a cell array of metabolite IDs for the metabolites for which
%       a score could be calculated.
%     - metNames : a cell array with the names of the metabolites in
%       "mets".
%     - metZScores : background-corrected Z-scores for differential
%       expression around each metabolite in "mets". The entries of all
%       fields are sorted by this score, highest first.
%     - metPValues : one-sided (upper-tail) P-values of "metZScores".
%     - metNGenes : number of neighbouring genes for each metabolite in
%       "mets".
%     - meanZ : average Z-scores for the genes around each metabolite in
%       "mets".
%     - stdZ : standard deviations of the Z-scores around each metabolite
%       in "mets".
%
% Examples
% --------
%     repMets = reporterMetabolites(model, genes, genePValues, ...
%         printResults, outputFile, geneFoldChanges);
%
% Notes
% -----
% For details about the algorithm, see Patil KR, Nielsen J, Uncovering
% transcriptional regulation of metabolism by using metabolic network
% topology. Proc. Natl Acad. Sci. USA 2005;102:2685-2689.
%
% The background correction uses the closed-form mean and standard
% deviation of the aggregate Z-score of n genes drawn at random from all
% scored genes, so the results are deterministic.

genes=convertCharArray(genes);
if isempty(genes)
    genes={};
end
p=parseRAVENargs(varargin, {'printResults',false; 'outputFile',[]; 'geneFoldChanges',[]});
printResults=p.printResults;
outputFile=p.outputFile;
geneFoldChanges=p.geneFoldChanges;

%Check some stuff
if numel(genes)~=numel(genePValues)
    EM='The number of genes and the number of Z-scores must be the same';
    error('RAVEN:badInput', '%s', EM);
end
if ~isfield(model,'rxnGeneMat')
    EM='The model structure must have a rxnGeneMat field';
    error('RAVEN:badInput', '%s', EM);
end

%All P-values that are given must lie in [0,1]; NaN means that no P-value
%is available and is removed below
badP=~isnan(genePValues) & (genePValues<0 | genePValues>1);
if any(badP)
    firstBad=find(badP,1);
    EM=sprintf('The P-values must lie between 0 and 1, but %d of them do not. The first is %g (gene %s)',nnz(badP),genePValues(firstBad),genes{firstBad});
    error('RAVEN:badInput', '%s', EM);
end

%Remove the genes which are not in the model
genePValues(~ismember(genes,model.genes))=[];
if any(geneFoldChanges)
    geneFoldChanges(~ismember(genes,model.genes))=[];
end
genes(~ismember(genes,model.genes))=[];

%Remove the genes that has NA P-value
genes(isnan(genePValues))=[];
if any(geneFoldChanges)
    geneFoldChanges(isnan(genePValues))=[];
end
genePValues(isnan(genePValues))=[];

%A P-value of 0 stands for one that is too small to be stored, so it gets the
%Z-score of the smallest number
genePValues=max(genePValues,realmin);

%Convert p-values to Z-scores. Uses base MATLAB erfcinv instead of the
%Statistics Toolbox norminv: -norminv(p) == sqrt(2)*erfcinv(2*p).
geneZScores=sqrt(2)*erfcinv(2*genePValues);

%This is to prevent errors if the p-values are exactly 1
geneZScores(geneZScores==-inf)=-15;

%For each metabolite, calculate the aggregate Z-score and keep track of the
%number of neighbouring genes
metZScores=nan(numel(model.mets),1);
%Sums are taken on Z-scores relative to their mean (found in two passes, the
%second relative to the first gene's Z-score), which keeps the rounding error
%proportional to the spread of the Z-scores instead of to their size
metZShifted=nan(numel(model.mets),1);
zCentre=0;
if ~isempty(geneZScores)
    zCentre=geneZScores(1)+mean(geneZScores-geneZScores(1));
end
metNGenes=nan(numel(model.mets),1);
meanZ=nan(numel(model.mets),1);
stdZ=nan(numel(model.mets),1);
%model.genes -> genes(filtered list) index, computed once rather than
%re-scanning the whole "genes" list (via ismember) for every metabolite,
%which is quadratic in a genome-scale model's mets x genes.
[~,geneIdxInList]=ismember(model.genes,genes);
for i=1:numel(model.mets)
    %Get the involved rxns
    I=model.S(i,:);

    %Get the involved genes
    [~, J]=find(model.rxnGeneMat(I~=0,:));

    %Find the genes in the gene list
    K=unique(geneIdxInList(J));
    K=K(K>0);
    
    %Calculate the aggregated Z-score for the metabolite
    if any(K)
        metZScores(i)=sum(geneZScores(K))/sqrt(numel(K));
        metZShifted(i)=sum(geneZScores(K)-zCentre)/sqrt(numel(K));
        meanZ(i)=mean(geneZScores(K));
        stdZ(i)=std(geneZScores(K));
        metNGenes(i)=numel(K);
    end
end

%Remove the metabolites which have no Z-scores, from all fields alike
noScore=isnan(metZScores);
mets=model.mets(~noScore);
metNames=model.metNames(~noScore);
metZShifted(noScore)=[];
metZScores(noScore)=[];
metNGenes(noScore)=[];
meanZ(noScore)=[];
stdZ(noScore)=[];

%Correct for background using the closed-form moments of the sampling
%distribution. For n genes drawn with replacement from the scored-gene pool
%(mean mu, population std sigma), the aggregate Z = sum(z)/sqrt(n) has:
%  E[Z] = sqrt(n)*mu  and  Std[Z] = sigma  (independent of n)
%so the corrected score is (metZ - sqrt(n)*mu) / sigma. When sigma is 0 (all
%scored genes have the same Z-score) no metabolite stands out from the
%background, and the corrected score is 0 (P-value 0.5). The moments are
%taken on Z-scores shifted by their mean, so that mu and the numerator keep
%their precision when the Z-scores are close to each other or the first one is
%an outlier. Identical Z-scores then give exactly 0 for the numerator, and the
%test of the spread of the Z-scores (0 up to 100*eps(max(abs(Z)))) only
%prevents a division of 0 by 0.
zShifted = geneZScores - zCentre;
muShifted = mean(zShifted);
sigma = std(zShifted,1);
if max(geneZScores)-min(geneZScores) > 100*eps(max(abs(geneZScores)))
    metZScores = (metZShifted - sqrt(metNGenes) .* muShifted) ./ sigma;
else
    metZScores = zeros(size(metZScores));
end

%Calculate the P-values (upper-tail of the standard normal). Uses the base
%MATLAB erfc so this does not depend on the Statistics Toolbox normcdf:
%1 - normcdf(z) == 0.5*erfc(z/sqrt(2)).
metPValues=0.5*erfc(metZScores/sqrt(2));

%Sort the results
[metZScores, I]=sort(metZScores,'descend');
mets=mets(I);
metNames=metNames(I);
metPValues=metPValues(I);
metNGenes=metNGenes(I);
meanZ=meanZ(I);
stdZ=stdZ(I);

%Prepare the output
repMets.mets=mets;
repMets.metNames=metNames;
repMets.metZScores=metZScores;
repMets.metPValues=metPValues;
repMets.metNGenes=metNGenes;
repMets.meanZ=meanZ;
repMets.stdZ=stdZ;

%Call this function recursively if geneFoldChanges has been specified
repMets(1).test='all';
if any(geneFoldChanges)
    repMets=[repMets;reporterMetabolites(model,genes(geneFoldChanges>=0),genePValues(geneFoldChanges>=0))];
    repMets=[repMets;reporterMetabolites(model,genes(geneFoldChanges<0),genePValues(geneFoldChanges<0))];
    repMets(2).test='only up';
    repMets(3).test='only down';
end

%This is for printing results to the screen. For printing a full list of
%all scores, specify a output file
%Escapes metabolite text before it is spliced into an fprintf template,
%since a literal "%" in e.g. a metabolite name would otherwise be misread
%as a format directive and swallow the remainder of the line.
esc=@(s) strrep(s,'%','%%');

if printResults==true
    for i=1:numel(repMets)
        fprintf(['TOP 20 REPORTER METABOLITES\nTEST TYPE: ' repMets(i).test '\nID\tNAME\tP-VALUE\n']);
        for j=1:min(20,numel(repMets(i).mets))
            fprintf([esc(repMets(i).mets{j}) '\t' esc(repMets(i).metNames{j}) '\t' num2str(repMets(i).metPValues(j)) '\n']);
        end
        fprintf('\n');
    end
end

%Print results to file
if ~isempty(outputFile)
    fid=fopen(char(outputFile),'w');
    for i=1:numel(repMets)
        fprintf(fid,['REPORTER METABOLITES USING TEST TYPE: ' repMets(i).test '\n']);
        fprintf(fid,'ID\tNAME\tZ-SCORE\tP-VALUE\tNUMBER OF NEIGHBOURS\tAVERAGE Z-SCORE\tSTD Z-SCORE\n');
        for j=1:numel(repMets(i).mets)
            fprintf(fid,[esc(repMets(i).mets{j}) '\t' esc(repMets(i).metNames{j}) '\t' num2str(repMets(i).metZScores(j)) '\t' num2str(repMets(i).metPValues(j)) '\t' num2str(repMets(i).metNGenes(j)) '\t' num2str(repMets(i).meanZ(j)) '\t' num2str(repMets(i).stdZ(j)) '\n']);
        end
    end
    fclose(fid);
end
end
