function [model, metProduction, essentialRxnsForTasks, addedRxnsForTasks, deletedDeadEndRxns, deletedRxnsInINIT, taskReport]=getINITModel(refModel, tissue, varargin)
% getINITModel  Generate a model using the original tINIT algorithm.
%
% Generates a model using the tINIT algorithm, from proteomics,
% transcriptomics, metabolomics and metabolic tasks in any combination (PLoS
% Comput Biol. 2012;8(5):e1002518, Mol Syst Biol. 2014;10:721).
%
% ftINIT replaces this function for context-specific model extraction. This
% function is kept to reproduce models built with the original tINIT. It
% issues a RAVEN:legacyMethod notice once per session, which
% warning('off','RAVEN:legacyMethod') silences.
%
% Not all settings are available through this function; runINIT and fitTasks
% can be called individually to set the others.
%
% Parameters
% ----------
% refModel : struct
%     a model structure in the closed form (no exchange reactions open),
%     imported with importModel(filename,false). A model that is not loaded
%     with importModel can lack the "unconstrained" field, and the function
%     then raises RAVEN:badInput. The field can be added with
%     model.unconstrained=false(numel(model.mets),1).
% tissue : char
%     tissue to score for. Must exist in either hpaData.tissues or
%     arrayData.tissues (scoreModel raises an error otherwise).
%
% Name-Value Arguments
% --------------------
% celltype : char
%     cell type to score for. Must exist in either hpaData.celltypes or
%     arrayData.celltypes (scoreModel raises an error otherwise). The default
%     is to use the maximum values among all the cell types for the tissue.
% hpaData : struct
%     HPA data structure from parseHPA (optional if arrayData is supplied,
%     default []).
% arrayData : struct
%     gene expression data structure (optional if hpaData is supplied, default
%     []). With fields:
%
%     - genes : cell array with the unique gene names.
%     - tissues : cell array with the tissue names. The list can contain
%       duplicates, as there can be multiple cell types per tissue.
%     - celltypes : cell array with the cell type names for each tissue.
%     - levels : GENESxTISSUES array with the expression level for each gene in
%       each tissue and cell type. NaN marks a gene that was not measured.
%     - threshold : a single value or a vector of gene expression thresholds,
%       above which genes are considered to be "expressed". If omitted, the
%       mean expression level of each gene across all tissues in arrayData
%       is used as the threshold.
%     - singleCells : binary value selecting whether to use the single-cell
%       algorithm to identify expressed genes. If used, the cell
%       subpopulations are specified in celltypes (default []).
%     - plotResults : true if single cell probability distributions are
%       plotted (default false).
% metabolomicsData : cell
%     cell array with metabolite names that the model should produce (default
%     []).
% taskFile : char
%     a task list in Excel format. See parseTaskList for details (default []).
% useScoresForTasks : logical
%     true if the calculated reaction scores are used as weights in the
%     fitting to tasks. Scores above -0.1 are set to -0.1 (default true).
% printReport : logical
%     true if a report is printed to the screen (default true).
% taskStructure : struct
%     task structure as returned by parseTaskList. It defines the tasks when
%     Excel sheets are not used and overrides taskFile (default []).
% params : struct
%     parameter structure for use by the INIT solver (default []).
% paramsFT : struct
%     parameter structure for the fitTasks step (default []).
% seed : double
%     seed for the random number generator used to break ties among genes
%     with equal uninformative (-Inf) scores, which makes the choice of the
%     kept gene reproducible across runs (default [], which leaves the rng
%     state unchanged).
%
% Returns
% -------
% model : struct
%     the resulting model structure.
% metProduction : double
%     array that indicates which of the metabolites in metabolomicsData could
%     be produced. The array is determined before the gap-filling for the
%     defined tasks. To see which metabolites can be produced in the final
%     model, use canExchange:
%
%     - -2 : metabolite name not found in model.
%     - -1 : metabolite found, but it could not be produced.
%     - 1 : metabolite could be produced.
% essentialRxnsForTasks : cell
%     cell array of the reactions which were essential to perform the tasks.
% addedRxnsForTasks : cell
%     cell array of the reactions which were added in order to perform the
%     tasks.
% deletedDeadEndRxns : cell
%     cell array of reactions deleted because they could not carry flux (INIT
%     requires a functional input model).
% deletedRxnsInINIT : cell
%     cell array of the reactions which were deleted by the INIT algorithm.
% taskReport : struct
%     structure with the results for each task. With fields:
%
%     - id : cell array with the id of the task.
%     - description : cell array with the description of the task.
%     - ok : boolean array with true if the task was successful.
%     - essential : cell array with cell arrays of essential reactions for the
%       task.
%     - gapfill : cell array of cell arrays of reactions included in the
%       gap-filling for the task.
%
% Notes
% -----
% The model keeps its exchange metabolites, since checkTasks
% and fitTasks put specific constraints on them for each task. The INIT
% algorithm removes exchange metabolites if any are present. Use
% importModel(file,false) to import a model with exchange metabolites
% remaining.
%
% See also
% --------
% ftINIT, prepINITModel, runINIT, scoreModel

legacyMethodNotice('getINITModel','ftINIT');

p=parseRAVENargs(varargin, {'celltype',[]; 'hpaData',[]; 'arrayData',[]; 'metabolomicsData',[]; 'taskFile',[]; 'useScoresForTasks',[]; 'printReport',[]; 'taskStructure',[]; 'params',[]; 'paramsFT',[]; 'seed',[]});
if ~isempty(p.seed)
    rng(p.seed);
end
celltype=p.celltype;
hpaData=p.hpaData;
arrayData=p.arrayData;
metabolomicsData=p.metabolomicsData;
taskFile=p.taskFile;
useScoresForTasks=p.useScoresForTasks;
printReport=p.printReport;
taskStructure=p.taskStructure;
params=p.params;
paramsFT=p.paramsFT;
if ~isempty(celltype)
    celltype=char(celltype);
end
if ~isempty(taskFile)
    taskFile=char(taskFile);
end
if isempty(useScoresForTasks)
    useScoresForTasks=true;
end
if isempty(printReport)
    printReport=true;
end

%Check that the model is in the closed form
if ~isfield(refModel,'unconstrained')
    EM='Exchange metabolites should normally not be removed from the model when using getINITModel. Use importModel(file,false) to import a model with exchange metabolites remaining (see the documentation for details)';
    error('RAVEN:badInput', '%s', EM);
end

%Create the task structure if not supplied
if any(taskFile) && isempty(taskStructure)
    taskStructure=parseTaskList(taskFile);
end


% sc-tINIT to identify confidence levels of gene expression
if ~isempty(arrayData) && isfield(arrayData,'singleCells')
    if arrayData.singleCells == 1
        % Check to ensure cell type is defined
        if ~isfield(arrayData,'celltypes')
            warning('RAVEN:warning', '%s', 'arrayData must contain cell type information if sc-tINIT is to be used');
        end
        if ~ismember(upper(celltype),upper(arrayData.celltypes))
            error('RAVEN:badInput', '%s', 'The cell type name does not match');
        end
        
        % Analyze only cell type of interest
        J= strcmpi(arrayData.celltypes,celltype);
        
        % Analyze only genes included in the reference model
        I=ismember(arrayData.genes,refModel.genes);
        
        % Convert expression data to population fractions
        binary_levels = arrayData.levels(I,J)~=0; % Classify each gene as detected (1) or not (0) in each cell
        cell_count_levels = sum(binary_levels,2); % Number of cells expressing each transcript
        cell_frac_levels = cell_count_levels/size(binary_levels,2); % Number of cells expressing each transcript

        % Bin cell_frac_counts manually
        x = 0:.01:1;
        for(i = 1:length(x))
            cell_frac_count(i) = sum(round(cell_frac_levels,2)==x(i));
        end
        
        % Fit four beta distributions
        cell_frac_count(cell_frac_count==0) = NaN; % Remove zeros from optimization
        cell_frac_count(1) = NaN; % Remove non-expressed genes from optimization
        x_lim = 1; % Somewhat arbitrary parameter to fit left tail of distr.
        myfun = @(par) sum((cell_frac_count(1:find(x>=x_lim,1)) - ...
            abs(par(1))*betapdf(x(1:find(x>=x_lim,1)),abs(par(2)),abs(par(3))) - ...
            abs(par(4))*betapdf(x(1:find(x>=x_lim,1)),abs(par(5)),abs(par(6))) - ...
            abs(par(7))*betapdf(x(1:find(x>=x_lim,1)),abs(par(8)),abs(par(9))) - ...
            abs(par(10))*betapdf(x(1:find(x>=x_lim,1)),abs(par(11)),abs(par(12)))).^2, 'omitnan');
        
        par0 = [4,2,100,7,2,30,7,5,20,5,15,20];
        opts = optimset('Display','off');
        [par,f_val] = fminsearch(myfun,par0,opts);
        par = abs(par);
        
        % Plot results
        if (isfield(arrayData,'plotResults'))
            if arrayData.plotResults == true
                figure(); hold on; plot(x,cell_frac_count,'ko','MarkerSize',5);
                plot(x,abs(par(1))*betapdf(x,abs(par(2)),abs(par(3))),'b-','LineWidth',1)
                plot(x,abs(par(4))*betapdf(x,abs(par(5)),abs(par(6))),'b-','LineWidth',1)
                plot(x,abs(par(7))*betapdf(x,abs(par(8)),abs(par(9))),'b-','LineWidth',1)
                plot(x,abs(par(10))*betapdf(x,abs(par(11)),abs(par(12))),'b-','LineWidth',1)
                plot(x,abs(par(1))*betapdf(x,abs(par(2)),abs(par(3))) + ...
                    abs(par(4))*betapdf(x,abs(par(5)),abs(par(6))) + ...
                    abs(par(7))*betapdf(x,abs(par(8)),abs(par(9))) + ...
                    abs(par(10))*betapdf(x,abs(par(11)),abs(par(12))),'-','Color',[.5 .5 .5],'LineWidth',2)
                xlabel('Expression Probability');ylabel('# of genes');set(gca,'FontSize',14,'LineWidth',1.25);
                title('Expression prediction','FontSize',18,'FontWeight','bold')
            end
        end
        
        % Score genes based on population expression (p = .05)
        exprs_cutoff_1 = find(cdf('beta',x,par(2),par(3)) >.95,1)-1; % Find index of no confidence genes
        exprs_cutoff_2 = find(cdf('beta',x,par(5),par(6)) >.95,1)-1; % Find index of low confidence genes
        exprs_cutoff_3 = find(cdf('beta',x,par(8),par(9)) >.95,1)-1; % Find index of low confidence genes
        exprs_cutoffs = sort([exprs_cutoff_1,exprs_cutoff_2,exprs_cutoff_3]);
        gene_scores = cell_frac_levels*0;
        gene_scores(cell_frac_levels <= x(exprs_cutoffs(1))) = 4; % Not detected
        gene_scores(logical((cell_frac_levels >= x(exprs_cutoffs(1))).*(cell_frac_levels < x(exprs_cutoffs(2))))) = 3; % Low detection
        gene_scores(logical((cell_frac_levels >= x(exprs_cutoffs(2))).*(cell_frac_levels < x(exprs_cutoffs(3))))) = 2; % Medium detection
        gene_scores(cell_frac_levels > x(exprs_cutoffs(3))) = 1; % High detection

        % Replace hpaData with singleCellData
        if printReport==true
            %warning()'s '%s' passes the message through literally, so its
            %"\n" must be resolved to a real newline beforehand, not left
            %to print as a literal backslash-n.
            warning('RAVEN:warning', '%s', sprintf('Single cell data is not currently compatible with HPA data. \n         Replacing hpaData with single cell-based scoring.'));
        end
        hpaData.genes = arrayData.genes;
        hpaData.tissues = arrayData.tissues;
        hpaData.celltypes = arrayData.celltypes;
        hpaData.levels = [{'High'},{'Medium'},{'Low'},{'None'}];
        hpaData.gene2Level = zeros(length(arrayData.genes),length(arrayData.celltypes));
        for i = 1:length(find(J))
            find_var = find(J,i);
            hpaData.gene2Level(I,find_var(end)) = gene_scores;
        end
        
        % Remove arrayData from the analysis
        clear arrayData
        arrayData=[];
    end
end

% The scores of this method are relative to the mean over the tissues, while
% scoreModel compares with 1 TPM when no threshold is given
if ~isempty(arrayData) && (~isfield(arrayData,'threshold') || isempty(arrayData.threshold))
    if numel(arrayData.tissues) < 2
        error('RAVEN:badInput', '%s', 'arrayData must contain measurements for at least two celltypes/tissues since the score is calculated based on the expression level compared to the overall average');
    end
    arrayData.threshold = mean(arrayData.levels,2,'omitnan');
end

if printReport==true
    if any(celltype)
        fprintf(['***Generating model for: ' tissue ' - ' celltype '\n']);
    else
        fprintf(['***Generating model for: ' tissue '\n']);
    end
    fprintf('-Using the legacy tINIT algorithm; ftINIT is the recommended method\n');
    if ~isempty(hpaData)
        fprintf('-Using HPA data\n');
    end
    if ~isempty(arrayData)
        fprintf('-Using array data\n');
    end
    if ~isempty(metabolomicsData)
        fprintf('-Using metabolomics data\n');
    end
    if ~isempty(taskFile) || ~isempty(taskStructure)
        fprintf('-Using metabolic tasks\n');
    end
    fprintf('\n');
    
    printScores(refModel,'Reference model statistics',hpaData,arrayData,tissue,celltype);
end

%Remove dead-end reactions to speed up the optimization and to
%differentiate between reactions removed by INIT and those that are
%dead-end
[~, deletedDeadEndRxns]=simplifyModel(refModel,true,false,true,true,true);
cModel=removeReactions(refModel,deletedDeadEndRxns,false,true);

%Store the connected model like this to keep track of stuff
if printReport==true
    printScores(cModel,'Pruned model statistics',hpaData,arrayData,tissue,celltype);
end

%If tasks have been defined, then go through them and get essential
%reactions
if ~isempty(taskStructure)
    [taskReport, essentialRxnMat]=checkTasks(cModel,[],printReport,true,true,taskStructure);
    
    essentialRxnsForTasks=cModel.rxns(any(essentialRxnMat,2));
    
    %Remove tasks that cannot be performed
    taskStructure(taskReport.ok==false)=[];
    if printReport==true
        printScores(removeReactions(cModel,setdiff(cModel.rxns,essentialRxnsForTasks),true,true),'Reactions essential for tasks',hpaData,arrayData,tissue,celltype);
    end
else
    essentialRxnsForTasks={};
end

%Score the connected model. isozymeScoring/complexScoring use one operator
%for both and/or (a rule reduces to a single statistic over its genes) and
%dataPrecedence is per-reaction, matching the original tINIT algorithm.
[rxnScores, geneScores]=scoreModel(cModel,hpaData,arrayData,tissue,celltype, ...
    'isozymeScoring','max','complexScoring','max','dataPrecedence','reaction');
%scoreModel marks an unmeasured gene NaN (removeLowScoreGenes reads that as
%"no evidence" and leaves it be); this algorithm instead needs -Inf, so an
%unmeasured gene never ranks equal-or-above a measured one further down.
geneScores(isnan(geneScores))=-Inf;

%Run the INIT algorithm. The exchange reactions that are used in the final
%reactions will be open, which does not fit with the last step. Therefore
%delete reactions from the original model instead of taking the output. The
%default implementation does not constrain reversible reactions to only
%carry flux in one direction. Runs without the constraints on reversibility
%and with all output allowed. This is to reduce the complexity of the
%problem.
[~, deletedRxnsInINIT, metProduction]=runINIT(simplifyModel(cModel),rxnScores,metabolomicsData,essentialRxnsForTasks,0,true,false,params);
initModel=removeReactions(cModel,deletedRxnsInINIT,true,true);
if printReport==true
    printScores(initModel,'INIT model statistics',hpaData,arrayData,tissue,celltype);
    printScores(removeReactions(cModel,setdiff(cModel.rxns,deletedRxnsInINIT),true,true),'Reactions deleted by INIT',hpaData,arrayData,tissue,celltype);
end

%The full model has exchange reactions in it. fitTasks calls on fillGaps,
%which automatically removes exchange metabolites (because it assumes that
%the reactions are constrained when appropriate). In this case the
%uptakes/outputs are retrieved from the task sheet instead. To prevent
%exchange reactions being used to fill gaps, they are delete from the
%reference model here.
initModel.id='INITModel';

%If gaps in the model should be filled using a task list
if ~isempty(taskStructure)
    %Remove exchange reactions and reactions already included in the INIT
    %model
    refModelNoExc=removeReactions(refModel,union(initModel.rxns,getExchangeRxns(refModel)),true,true);
    
    %At this stage the model is fully connected and most of the genes with
    %good scores should have been included. The final gap-filling should
    %take the scores of the genes into account, so that "rather bad"
    %reactions are preferred to "very bad" reactions. However, reactions
    %with positive scores will be included even if they are not connected
    %in the current formulation. Therefore, such reactions will have to be
    %assigned a small negative score instead.
    if useScoresForTasks==true
        refRxnScores=scoreModel(refModelNoExc,hpaData,arrayData,tissue,celltype, ...
            'isozymeScoring','max','complexScoring','max','dataPrecedence','reaction');
        [outModel, addedRxnMat]=fitTasks(initModel,refModelNoExc,[],true,min(refRxnScores,-0.1),taskStructure,paramsFT);
    else
        [outModel, addedRxnMat]=fitTasks(initModel,refModelNoExc,[],true,[],taskStructure,paramsFT);
    end
    if printReport==true
        printScores(outModel,'Functional model statistics',hpaData,arrayData,tissue,celltype);
        printScores(removeReactions(outModel,intersect(outModel.rxns,initModel.rxns),true,true),'Reactions added to perform the tasks',hpaData,arrayData,tissue,celltype);
    end
    
    addedRxnsForTasks=refModelNoExc.rxns(any(addedRxnMat,2));
else
    outModel=initModel;
    addedRxnMat=[];
    addedRxnsForTasks={};
end

%The model can now perform all the tasks defined in the task list. The
%algorithm cannot deal with gene-complexes at the moment. It is therefore
%ok to remove bad genes from a reaction (as long as at least one gene is
%kept)
model=outModel;

[~, I]=ismember(model.genes,cModel.genes); %All should be found
%This is a little weird way to make sure that only one bad gene is included
%if there are no good ones (since all -Inf==max(-Inf))
geneScores(isinf(geneScores))=-1000+rand(sum(isinf(geneScores)),1);

model.grRules(:)={''};
for i=1:numel(model.rxns)
    ids=find(model.rxnGeneMat(i,:));
    if numel(ids)>1
        scores=geneScores(I(ids));
        %Only keep the positive ones if possible
        model.rxnGeneMat(i,ids(~(scores>0 | scores==max(scores))))=0;
    end
    %Rewrite the grRules to be only OR
    if isfield(model,'grRules')
        J=find(model.rxnGeneMat(i,:));
        for j=1:numel(J)
            model.grRules{i}=[model.grRules{i} '(' model.genes{J(j)} ')'];
            if j<numel(J)
                model.grRules{i}=[model.grRules{i} ' or '];
            end
        end
    end
end

%Find all genes that are not used and delete them
I=sum(model.rxnGeneMat)==0;
model.genes(I)=[];
model.rxnGeneMat(:,I)=[];
if isfield(model,'geneShortNames')
    model.geneShortNames(I)=[];
end
if isfield(model,'proteins')
    model.proteins(I)=[];
end
if isfield(model,'geneMiriams')
    model.geneMiriams(I)=[];
end
if isfield(model,'geneFrom')
    model.geneFrom(I)=[];
end
if isfield(model,'geneComps')
    model.geneComps(I)=[];
end

%At this stage the model will contain some exchange reactions but probably
%not all (and maybe zero). This can be inconvenient, so all exchange
%reactions from the reference model are added, except for those which
%involve metabolites that are not in the model.

%First delete and included exchange reactions in order to prevent the order
%from changing
model=removeReactions(model,getExchangeRxns(model));

%Create a model with only the exchange reactions in refModel
excModel=removeReactions(refModel,setdiff(refModel.rxns,getExchangeRxns(refModel)),true,true);

%Find the metabolites there which are not exchange metabolites and which do
%not exist in the output model
I=~ismember(excModel.mets,model.mets) & excModel.unconstrained==0;

%Then find those reactions and delete them
[~, J]=find(excModel.S(I,:));
excModel=removeReactions(excModel,J,true,true);

%Merge with the output model
model=mergeModels({model;excModel},'metNames');
model.id='INITModel';
model.name=['Automatically generated model for ' tissue];
if any(celltype)
    model.name=[model.name ' - ' celltype];
end

if printReport==true
    printScores(model,'Final model statistics',hpaData,arrayData,tissue,celltype);
end

%Add information about essential reactions and reactions included for
%gap-filling and return a taskReport
if ~isempty(taskStructure)
    I=find(taskReport.ok); %Ignore failed tasks
    for i=1:numel(I)
        taskReport.essential{I(i),1}=cModel.rxns(essentialRxnMat(:,I(i)));
        taskReport.gapfill{I(i),1}=refModelNoExc.rxns(addedRxnMat(:,i));
    end
else
    taskReport=[];
end

%Fix grRules and reconstruct rxnGeneMat
[grRules,rxnGeneMat] = standardizeGrRules(model,true);
model.grRules = grRules;
model.rxnGeneMat = rxnGeneMat;
end

%This is for printing a summary of a model
function [rxnS, geneS]=printScores(model,name,hpaData,arrayData,tissue,celltype)
[a, b]=scoreModel(model,hpaData,arrayData,tissue,celltype, ...
    'isozymeScoring','max','complexScoring','max','dataPrecedence','reaction');
b(isnan(b))=-Inf;
rxnS=mean(a);
geneS=mean(b(~isinf(b)));
fprintf([name ':\n']);
fprintf(['\t' num2str(numel(model.rxns)) ' reactions, ' num2str(numel(model.genes)) ' genes\n']);
fprintf(['\tMean reaction score: ' num2str(rxnS) '\n']);
fprintf(['\tMean gene score: ' num2str(geneS) '\n']);
fprintf(['\tReactions with positive scores: ' num2str(100*sum(a>0)/numel(a)) '%%\n\n']);
end

%Local beta probability density function, equivalent to the Statistics and
%Machine Learning Toolbox betapdf but using only base MATLAB (beta). This
%avoids a dependency on that toolbox. The density is zero outside [0,1].
function y=betapdf(x,a,b)
y=zeros(size(x));
k=x>=0 & x<=1;
y(k)=(x(k).^(a-1)).*((1-x(k)).^(b-1))/beta(a,b);
end
