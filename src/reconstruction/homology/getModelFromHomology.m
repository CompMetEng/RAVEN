function [draftModel, hitGenes]=getModelFromHomology(models,blastStructure,...
    getModelFor,varargin)
% getModelFromHomology  Construct a new model from existing models and homology.
%
% Constructs a new model from a set of existing models and gene homology
% information.
%
% Parameters
% ----------
% models : cell
%     a cell array of model structures to build the model from. These
%     models must be sorted by importance in decreasing order.
% blastStructure : struct
%     a blastStructure as produced by getBlast, getDiamond,
%     hitsFromSuppOrth, runSuppOrth or makeFakeBlastStructure.
% getModelFor : char
%     a three-four letter abbreviation of the organism to build a model
%     for. Must have BLASTP hits in both directions to the organisms in
%     "models".
%
% Name-Value Arguments
% --------------------
% preferredOrder : cell
%     the order in which reactions are added from the models, as a cell array
%     of model IDs. One gene results in reactions from one model only (default
%     {}, the order of "models", so the closest organism should come first).
%     'all' includes the reactions of all models, with a copy of a reaction
%     from each model that has it (the default in earlier versions). A gene of a later model that maps to a new gene which an
%     earlier model already maps loses its mappings and counts as a subunit
%     without an ortholog, so complexPolicy decides what happens to it. For
%     the rule (a and b) or x with a taken by an earlier model, "flag" gives
%     (OLD_MODELID_a and nb) or nx, "keep" gives nb or nx and "drop" gives nx.
%     A reaction that has genes, none of which keeps a mapping, is not included.
%     The list must contain the id of every model.
% strictness : double
%     integer that specifies which reactions are included (default 1):
%
%     - 1 : map new genes to old for all pairs which have BLASTP results
%       that pass the filters (maxE, minLen, minIde) in both directions.
%     - 2 : map new genes to old for all pairs which have BLASTP results
%       that pass the filters in one direction, selected by mapNewGenesToOld.
%     - 3 : apply the filters (maxE, minLen, minIde), retain only the best hit
%       (highest bitscore, ties included) among the hits that passed them for
%       each query gene in each direction separately, then map new genes to
%       old for all pairs which have BLASTP results in both directions.
% onlyGenesInModels : logical
%     consider BLASTP results only for genes that exist in the models. This
%     tends to import a larger fraction from the existing models but may
%     give less reliable results. Changes the result only if strictness=3
%     (default false).
% maxE : double
%     only look at genes with E-values < this value (default 10^-30). With
%     the defaults of minLen and minIde, it removes 1 to 2 % of the gene
%     pairs, mainly short proteins.
% minLen : double
%     only look at genes with alignment length >= this value (default 100).
%     Values of 50 and 100 gave the same score in the calibration, and 200
%     a lower one.
% minIde : double
%     only look at genes with identity >= this value (default 40 (%)).
%     This filter has the largest effect on the draft. The defaults suit a
%     template that is a close relative. For a distant bacterial template,
%     strictness 3, minIde 25, minLen 50 and maxE 1e-10 found more
%     reactions; for distant eukaryotes, no setting was clearly better than
%     the defaults. See the study "Homology cut-off calibration" on
%     https://raven-docs.readthedocs.io.
% mapNewGenesToOld : logical
%     determines how to match genes when strictness is 2: true maps the new
%     genes to the old, false maps the old genes to the new (default true).
% complexPolicy : char
%     what happens to an "and"-linked subunit without an ortholog (case
%     insensitive): "flag" keeps the reaction with the subunit renamed
%     OLD_MODELID_geneName, for review; "keep" drops that subunit; "drop"
%     drops each complex that has such a subunit and drops the reaction when
%     no complex remains (default "flag"). With every policy, a group of
%     isozymes ("or") counts as a missing subunit only when none of its members
%     has an ortholog, and "and" binds tighter than "or". Under "drop", a
%     complex is one "and"-linked alternative of the rule, as in its
%     disjunctive normal form. The rule is not rewritten to its normal form,
%     and a complex that contains another complex is kept. For the rule
%     (A and B) or (C and D) without an ortholog of B, the draft has the
%     orthologs of C and D.
% keepGeneFree : logical
%     also transfer the template reactions that have no grRule (spontaneous,
%     transport, exchange, artificial). By default they are dropped, because
%     no gene supports them in the new organism. When the template is a
%     curated reference whose gene-free reactions belong in every derived
%     model, true transfers them. With several templates, a gene-free
%     reaction comes in once per template (default false).
% preserveNotes : logical
%     keep rxnNotes and rxnConfidenceScores of each transferred reaction from
%     the template. By default the notes say the reaction was included by
%     getModelFromHomology and the confidence score is 2. The rxnReferences of
%     the template reactions are always kept (default false).
%
% Returns
% -------
% draftModel : struct
%     a model structure for the new organism.
% hitGenes : struct
%     structure with the fields oldGenes (the template genes that were
%     mapped) and newGenes (the corresponding genes of the new organism).
%
% Examples
% --------
%     draftModel = getModelFromHomology(models, blastStructure, getModelFor);
%
% Notes
% -----
% The models in the "models" structure should name the metabolites in the
% same manner, have their reversible reactions in the same direction (run
% sortModel), and use the same compartment names. To avoid keeping
% unnecessary old genes, the models should not have "or"-relations in their
% grRules (use expandModel).
%
% The gene ids of the new organism in blastStructure become its gene ids in
% the draft model, so they cannot contain whitespace, parentheses, "|" or
% "&". FASTA headers from UniProt, such as "sp|P33284|HXK_KLULA", should be
% reduced to the accession first.
%
% The resulting draft model contains only reactions associated with
% orthologous genes, plus the gene-free ones with keepGeneFree. With
% complexPolicy "flag", the old (original) genes involved in "and" relations
% in grRules without any orthologs are included in the draft model as
% OLD_MODELID_geneName, where whitespace, parentheses, "|" and "&" in MODELID
% are replaced by "_". A gene that several template genes map to appears
% once in a grRule. The draft does not keep the version, date or
% descriptive annotation of the templates.
%
% "to" and "from" are relative to the new organism: "to" is a BLAST search from
% a template organism to the new organism, "from" is a search from the new
% organism to a template organism.
%
% The hits can also come from SuppOrth consensus orthologs (hitsFromSuppOrth,
% runSuppOrth). Their e-value, identity and alignment length are
% placeholders that pass the filters, so minSupport and the other filters of
% hitsFromSuppOrth decide which pairs are used.
%
% See also
% --------
% getBlast, getDiamond, hitsFromSuppOrth, runSuppOrth, makeFakeBlastStructure

hitGenes.oldGenes = [];  % collect the old genes from the template model (organism)
hitGenes.newGenes = [];  % collect the new genes of the draft model (target organism)

getModelFor=char(getModelFor);

p=parseRAVENargs(varargin, {'preferredOrder',[]; 'strictness',1; ...
    'onlyGenesInModels',false; 'maxE',10^-30; 'minLen',100; 'minIde',40; ...
    'mapNewGenesToOld',true; 'complexPolicy','flag'; 'keepGeneFree',false; ...
    'preserveNotes',false});
complexPolicy=lower(char(p.complexPolicy));
if ~ismember(complexPolicy,{'flag','keep','drop'})
    error('complexPolicy must be "flag", "keep" or "drop", not "%s"',complexPolicy);
end
keepGeneFree=p.keepGeneFree;
preserveNotes=p.preserveNotes;
preferredOrder=p.preferredOrder;
%'all' combines the reactions of all models without an order
combineAll=(ischar(preferredOrder) || (isstring(preferredOrder) && isscalar(preferredOrder))) && strcmpi(preferredOrder,'all');
if combineAll || isempty(preferredOrder)
    preferredOrder=[];
else
    preferredOrder=convertCharArray(preferredOrder);
    [row,col]=size(preferredOrder);
    if col>row
        preferredOrder=transpose(preferredOrder);
    end
end
switch p.strictness
    case 2
        bidirectional=false; bestHitsOnly=false;
    case 3
        bidirectional=true;  bestHitsOnly=true;
    otherwise
        bidirectional=true;  bestHitsOnly=false;
end
onlyGenesInModels=p.onlyGenesInModels;
maxE=p.maxE;
minLen=p.minLen;
minIde=p.minIde;
mapNewGenesToOld=p.mapNewGenesToOld;

if isfield(models,'S')
    models={models};
end
    
%Check that all the information is in the blast structure
modelNames=cell(numel(models),1);
for i=1:numel(models)
    modelNames{i}=models{i}.id;
    %Gene short names, geneMiriams and proteins are often different
    %between species, safer not to include them
    if isfield(models{i},'geneShortNames')
        models{i}=rmfield(models{i},'geneShortNames');
    end
    if isfield(models{i},'geneMiriams')
        models{i}=rmfield(models{i},'geneMiriams');
    end
    if isfield(models{i},'proteins')
        models{i}=rmfield(models{i},'proteins');
    end
    %The geneFrom field also loses meaning if the genes are replaced by
    %orthologs
    if isfield(models{i},'geneFrom')
        models{i}=rmfield(models{i},'geneFrom');
    end
end

%The ids in blastStructure are the id of the new organism or of a template,
%and can differ from them in case
knownIds=[{getModelFor};modelNames];
for i=1:numel(blastStructure)
    for f={'fromId','toId'}
        id=blastStructure(i).(f{1});
        match=find(strcmp(id,knownIds),1);
        if isempty(match)
            match=find(strcmpi(id,knownIds),1);
        end
        if isempty(match)
            error('RAVEN:badInput',['While the blastStructure contains sequences from '...
                'organismID "%s" (as\nprovided in getBlast), none of '...
                'template models have this id (as model.id)'],string(id));
        end
        blastStructure(i).(f{1})=knownIds{match};
    end
end

%A reaction can only be ordered if its model is in preferredOrder
if isempty(preferredOrder) && ~combineAll
    preferredOrder=modelNames;
end
if ~isempty(preferredOrder)
    notOrdered=setdiff(modelNames,preferredOrder,'stable');
    if ~isempty(notOrdered)
        error('RAVEN:badInput','preferredOrder does not contain the template model(s): %s',...
            strjoin(notOrdered,', '));
    end
    preferredOrder=preferredOrder(ismember(preferredOrder,modelNames));
end

%Check that genes do not begin with ( or end with ), as this makes problematic grRules
for i=1:numel(blastStructure)
    problemGenes = startsWith(blastStructure(i).fromGenes,'(') | endsWith(blastStructure(i).fromGenes,')');
    if any(problemGenes)
        error(['One or multiple gene identifiers from ' blastStructure(i).fromId ...
               ' starts with ''('' and/or ends with '')'', which is not allowed'])
    end
end

%Assume for now that all information is there and that it is correct. This
%is important to fix since no further checks are being made!

%Check whether provided fasta files use the same gene identifiers as
%provided template models
for i=1:numel(blastStructure)
    if ~strcmp(blastStructure(i).fromId,getModelFor)
        j=find(strcmp(blastStructure(i).fromId,modelNames),1);
        k=sum(ismember(blastStructure(i).fromGenes,models{j}.genes));
        if k<(numel(models{j}.genes)*0.05)
            error(['Less than 5%% of the genes in the template model '...
                'with model.id "%s"\ncan be found in the blastStructure. '...
                'Ensure that the protein FASTA\nused in getBlast and '...
                'the template model used in getModelFromHomology\nuse '...
                'the same style of gene identifiers'],models{j}.id)
        end
    end
end

%Standardize grRules of template models
for i=1:length(models)
    fprintf('\nStandardizing grRules of template model with ID "%s" ...',models{i}.id);
    [models{i}.grRules,models{i}.rxnGeneMat]=standardizeGrRules(models{i},false);
end
fprintf(' done\n');

%Remove all gene matches that are below the cutoffs
for i=1:numel(blastStructure)
    indexes=blastStructure(i).evalue<maxE & blastStructure(i).aligLen>=minLen & blastStructure(i).identity>=minIde; %Do it in this direction to lose NaNs
    blastStructure(i).fromGenes(~indexes)=[];
    blastStructure(i).toGenes(~indexes)=[];
    blastStructure(i).evalue(~indexes)=[];
    blastStructure(i).identity(~indexes)=[];
    blastStructure(i).aligLen(~indexes)=[];
    blastStructure(i).bitscore(~indexes)=[];
    blastStructure(i).ppos(~indexes)=[];
end

%Remove all reactions from the models that have no genes encoding for them,
%unless keepGeneFree. Also remove all genes that encode for no reactions.
%There should not be any but there might be mistakes
geneFreeRxns=cell(numel(models),1);
geneFreeRxns(:)={{}};
for i=1:numel(models)
    [hasGenes, ~]=find(models{i}.rxnGeneMat);
    hasNoGenes=1:numel(models{i}.rxns);
    hasNoGenes(hasGenes)=[];
    if keepGeneFree
        geneFreeRxns{i}=models{i}.rxns(hasNoGenes);
    else
        models{i}=removeReactions(models{i},hasNoGenes,true,true);
    end
end

%Create a structure that contains all genes used in the blasts in any
%direction for each of the models in "models" and for the new organism. The
%first cell is for the new organism and then according to the preferred
%order. If no such order is supplied, then according to the order in
%"models"
allGenes=cell(numel(models)+1,1);
if isempty(preferredOrder)
    useOrder=modelNames;
else
    useOrder=preferredOrder;
end

%Get the corresponding indexes for those models in the "models" structure
useOrderIndexes=zeros(numel(models),1);
for i=1:numel(models)
    [~, index]=ismember(models{i}.id,useOrder);
    useOrderIndexes(index)=i;
end

%Remove all genes from the blast structure that have no genes in the models
if onlyGenesInModels==true
    for i=1:numel(blastStructure)
        %A template gene has to be in the model of that template
        if strcmp(blastStructure(i).fromId,getModelFor)
            template=find(strcmp(blastStructure(i).toId,modelNames),1);
            I=ismember(blastStructure(i).toGenes,models{template}.genes);
        else
            template=find(strcmp(blastStructure(i).fromId,modelNames),1);
            I=ismember(blastStructure(i).fromGenes,models{template}.genes);
        end
        blastStructure(i).fromGenes(~I)=[];
        blastStructure(i).toGenes(~I)=[];
        blastStructure(i).evalue(~I)=[];
        blastStructure(i).identity(~I)=[];
        blastStructure(i).aligLen(~I)=[];
        blastStructure(i).bitscore(~I)=[];
        blastStructure(i).ppos(~I)=[];
        
        %Check that no matching in blastStructure is empty. This happens if
        %no genes in the models are present in the corresponding sheet
        if isempty(blastStructure(i).fromGenes)
            EM=['No genes in matching from ' blastStructure(i).fromId ' to ' blastStructure(i).toId ' are present in the corresponding model'];
            error('RAVEN:badInput', '%s', EM);
        end
    end
end

%If only best orthologs are to be used then all other measurements are
%deleted from the blastStructure. All code after this stays the same. This
%means that preferred order can still matter. The best ortholog is selected
%by bitscore, which unlike E-value does not shift when the search database
%changes size.
if bestHitsOnly
    for i=1:numel(blastStructure)
        keep=false(numel(blastStructure(i).toGenes),1);
        [allFromGenes, ~, I]=unique(blastStructure(i).fromGenes);

        %It would be nice to get rid of this loop
        for j=1:numel(allFromGenes)
            allMatches=find(I==j);
            bestMatches=allMatches(blastStructure(i).bitscore(allMatches)==max(blastStructure(i).bitscore(allMatches)));

            %Keep the best matches
            keep(bestMatches)=true;
        end

        %Delete all matches that were not best matches
        blastStructure(i).fromGenes(~keep)=[];
        blastStructure(i).toGenes(~keep)=[];
        blastStructure(i).evalue(~keep)=[];
        blastStructure(i).identity(~keep)=[];
        blastStructure(i).aligLen(~keep)=[];
        blastStructure(i).bitscore(~keep)=[];
        blastStructure(i).ppos(~keep)=[];
    end
end

useOrder=[{getModelFor};useOrder];

for i=1:numel(blastStructure)
    [~, toIndex]=ismember(blastStructure(i).toId,useOrder);
    [~, fromIndex]=ismember(blastStructure(i).fromId,useOrder);
    
    %Add all genes to the corresponding list in allGenes
    allGenes{toIndex}=[allGenes{toIndex};blastStructure(i).toGenes];
    allGenes{fromIndex}=[allGenes{fromIndex};blastStructure(i).fromGenes];
end

%Keep only the unique gene names
maxOtherGeneNr=0; %Determines the dimension of the connectivity matrixes
for i=1:numel(allGenes)
    allGenes{i}=unique(allGenes{i});
    if i>1
        if numel(allGenes{i})>maxOtherGeneNr
            maxOtherGeneNr=numel(allGenes{i});
        end
    end
end

%Generate a cell array of matrixes that describes how the genes in the new
%organism map to the models. Each cell matches to the corresponding model
%in useOrder (starting at 2 of course). First dimension is gene in new
%organism, second which gene it is in the other organism. The second matrix
%describes how they map back.

%As it is now, a significant match is indicated by a 1. This could be
%expanded to contain some kind of significance level. The first dimension
%is still the genes in the new model.

allTo=cell(numel(useOrder)-1,1);
allFrom=cell(numel(useOrder)-1,1);

for i=1:numel(useOrder)-1
    allTo{i}=sparse(numel(allGenes{1}),numel(allGenes{i+1}));
    allFrom{i}=sparse(numel(allGenes{1}),numel(allGenes{i+1}));
end

%Fill the matches to other species
for i=1:numel(blastStructure)
    if strcmp(blastStructure(i).toId,getModelFor)
        %This was "to" the new organism. They should all match so no checks
        %are being made
        [~, a]=ismember(blastStructure(i).toGenes,allGenes{1});
        [~, fromModel]=ismember(blastStructure(i).fromId,useOrder);
        [~, b]=ismember(blastStructure(i).fromGenes,allGenes{fromModel});
        idx = sub2ind(size(allTo{fromModel-1}), a, b);
        allTo{fromModel-1}(idx)=1;
    else
        %This was "from" the new organism
        [~, a]=ismember(blastStructure(i).fromGenes,allGenes{1});
        [~, toModel]=ismember(blastStructure(i).toId,useOrder);
        [~, b]=ismember(blastStructure(i).toGenes,allGenes{toModel});
        idx = sub2ind(size(allFrom{toModel-1}), a, b);
        allFrom{toModel-1}(idx)=1;
    end
end

%Now we have all the gene matches in a convenient way. For all the genes in
%the new organism get the genes that should be included from other
%organisms. If all genes should be included this simply means keep the
%allFrom matrix as it is. If only orthologs which could be mapped in both
%BLAST directions are to be included then only those elements are kept.

finalMappings=cell(numel(useOrder)-1,1);
if bidirectional
    for j=1:numel(allFrom)
        finalMappings{j}=allTo{j}~=0 & allFrom{j}~=0;
    end
else
    if mapNewGenesToOld==true
        finalMappings=allFrom;
    else
        finalMappings=allTo;
    end
end

%Remove all genes from the mapping that are not in the models. This does not
%do much if only genes in the models were used for the original mapping.
%Also simplify the finalMapping and allGenes structures so that they only
%contain mappings that exist
usedNewGenes=false(numel(allGenes{1}),1);

for i=1:numel(allGenes)-1
    %First remove mappings for those genes that are not in the model
    if onlyGenesInModels==false
        a=ismember(allGenes{i+1},models{useOrderIndexes(i)}.genes);
        finalMappings{i}(:,~a)=false;
    end
    
    %Then remove unused ones and simplify
    [a, b]=find(finalMappings{i});
    usedGenes=false(numel(allGenes{i+1}),1);
    usedNewGenes(a)=true;
    usedGenes(b)=true;
    finalMappings{i}=finalMappings{i}(:,usedGenes);
    allGenes{i+1}=allGenes{i+1}(usedGenes);
end

%Remove all new genes that have not been mapped to anything
allGenes{1}=allGenes{1}(usedNewGenes);
for i=1:numel(finalMappings)
    finalMappings{i}=finalMappings{i}(usedNewGenes,:);
end

%Gene ids end up in grRules, which are split at whitespace and parentheses,
%and which COBRA also splits at "|" and "&"
unusable=allGenes{1}(~cellfun(@isempty,regexp(allGenes{1},'[\s()|&]','once')));
if ~isempty(unusable)
    error('RAVEN:badInput',['%d gene ids of "%s" cannot be written into a grRule, '...
        'because they contain whitespace, parentheses, "|" or "&": %s. Map them '...
        'to gene ids first, or use the accession alone for UniProt headers such '...
        'as "sp|P33284|HXK_KLULA".'],numel(unusable),getModelFor,...
        strjoin(unusable(1:min(3,end))',', '));
end

%Now is it time to choose which reactions should be included from which
%models. If there is a preferred order specified then each gene can only
%result in reactions from one model, otherwise they should all be included

%Start by simplifying the models by removing genes/reactions that are not
%used. This is where it gets weird with complexes, especially "or"
%complexes. In this step only reactions which are encoded by one single
%gene, or where all genes should be deleted, are deleted. The info on the
%full complex is still present in the grRules

for i=1:numel(models)
    a=ismember(models{useOrderIndexes(i)}.genes,allGenes{i+1});
    
    %Remove reactions that are not associated to any of the genes in
    %allGenes, thereby also keeping complexes where only for one of the
    %genes was matched
    [rxnsToKeep,~] = find(models{useOrderIndexes(i)}.rxnGeneMat(:,a));
    rxnsToRemove = repmat(1,numel(models{useOrderIndexes(i)}.rxns),1);
    rxnsToRemove(rxnsToKeep) = 0;
    rxnsToRemove(ismember(models{useOrderIndexes(i)}.rxns,geneFreeRxns{useOrderIndexes(i)})) = 0;
    rxnsToRemove = find(rxnsToRemove);
    models{useOrderIndexes(i)}=removeReactions(models{useOrderIndexes(i)},rxnsToRemove,true,true,true);
end

%Since mergeModels function will be used in the end, the models are
%simplified further by deleting genes/reactions in the order specified by
%preferredOrder. This means that the last model will only contain reactions
%for genes that mapped only to that model

allUsedGenes=false(numel(allGenes{1}),1);

if ~isempty(preferredOrder) && numel(models)>1
    [usedGenes, ~]=find(finalMappings{1}); %All that are used in the first model in preferredOrder
    allUsedGenes(usedGenes)=true;
    for i=2:numel(finalMappings)
        [usedGenes, ~]=find(finalMappings{i});
        usedGenes=unique(usedGenes);
        a=ismember(usedGenes,find(allUsedGenes));
        
        [~, genesToDelete]=find(finalMappings{i}(usedGenes(a),:)); %IMPORTANT! IS it really correct to remove all genes that map?
        genesToDelete=unique(genesToDelete); %Maybe not needed, but for clarity if nothing else
        
        %The genes that were already found lose their mappings and are
        %treated as genes without an ortholog
        finalMappings{i}(:,genesToDelete)=[];
        allGenes{i+1}(genesToDelete)=[];
        
        %Only a new gene that still has a mapping is taken by this model
        [usedGenes, ~]=find(finalMappings{i});
        allUsedGenes(usedGenes)=true;
        
        %Remove the reactions that have no gene with a mapping left
        if ~isempty(genesToDelete)
            a=ismember(models{useOrderIndexes(i)}.genes,allGenes{i+1});
            [rxnsToKeep,~] = find(models{useOrderIndexes(i)}.rxnGeneMat(:,a));
            rxnsToRemove = repmat(1,numel(models{useOrderIndexes(i)}.rxns),1);
            rxnsToRemove(rxnsToKeep) = 0;
            rxnsToRemove(ismember(models{useOrderIndexes(i)}.rxns,geneFreeRxns{useOrderIndexes(i)})) = 0;
            models{useOrderIndexes(i)}=removeReactions(models{useOrderIndexes(i)},find(rxnsToRemove),true,true,true);
        end
    end
end

%Now loop through the models and update the gene associations. Genes not
%belonging to the new organism will be renamed as "OLD_MODELID_gene"
for i=1:numel(models)
    %Find all the new genes that should be used for this model
    [newGenes, oldGenes]=find(finalMappings{i});
    
    %Create a new gene list with the genes from the new organism and those
    %genes that could not be removed
    replaceableGenes=allGenes{i+1}(unique(oldGenes));
    nonReplaceableGenes=setdiff(models{useOrderIndexes(i)}.genes,replaceableGenes);
    fullGeneList=[allGenes{1}(unique(newGenes));nonReplaceableGenes];
    
    %Just to save some indexing later. This is the LAST index of
    %replaceable ones
    nonRepStartIndex=numel(unique(newGenes));
    
    %Positions of the genes of the model in the mappings and in the
    %non-replaceable genes, and of the new genes in the new gene list
    [~, mapIndexes]=ismember(models{useOrderIndexes(i)}.genes,allGenes{i+1});
    [~, nonReplaceableIndexes]=ismember(models{useOrderIndexes(i)}.genes,nonReplaceableGenes);
    [~, newGeneIndexes]=ismember(allGenes{1},fullGeneList);
    oldPrefix=['OLD_' regexprep(models{useOrderIndexes(i)}.id,'[\s()|&]','_') '_'];
    
    %Construct a new rxnGeneMat
    newRxnGeneMat=sparse(numel(models{useOrderIndexes(i)}.rxns),numel(fullGeneList));
    
    %Now update the rxnGeneMat. This is a little tricky and could
    %probably be done in a more efficient way, but I just loop through the
    %reactions and add them one by one
    for j=1:numel(models{useOrderIndexes(i)}.rxns)
        %Get the old genes encoding for this reaction
        [~, oldGeneIds]=find(models{useOrderIndexes(i)}.rxnGeneMat(j,:));

        %Tokenize the grRule once; all gene substitutions operate on the
        %token list so that no gene ID can partially match another.
        tokens=gprTokenize(models{useOrderIndexes(i)}.grRules{j});

        %Update the matrix for each gene. This includes replacing one gene
        %with several new ones if there were several matches
        for k=1:numel(oldGeneIds)
            geneName=models{useOrderIndexes(i)}.genes(oldGeneIds(k));

            %First search in the mappable genes
            mapIndex=mapIndexes(oldGeneIds(k));

            if mapIndex>0
                % add the old genes
                hitGenes.oldGenes = [hitGenes.oldGenes, {geneName}];

                %Get the new genes for that gene
                a=find(finalMappings{i}(:,mapIndex));

                %Find the positions of these genes in the final gene list
                b=newGeneIndexes(a);

                %Update the matrix
                newRxnGeneMat(j,b)=1;

                %Build repString for hitGenes (display only)
                repString=fullGeneList{b(1)};
                if numel(b)>1
                    for l=2:numel(b)
                        repString=[repString ' or ' fullGeneList{b(l)}]; %#ok<AGROW>
                    end
                    repString=['(' repString ')'];
                end
                hitGenes.newGenes = [hitGenes.newGenes, {repString}];

                %Replace the old gene token with the new gene(s)
                tokens=gprReplaceToken(tokens,geneName{1},fullGeneList(b));
            else
                %Then search in the non-replaceable genes. There could only
                %be one match here
                index=nonReplaceableIndexes(oldGeneIds(k));

                %Update the matrix
                newRxnGeneMat(j,nonRepStartIndex+index)=1;

                tokens=gprReplaceToken(tokens,geneName{1},{[oldPrefix geneName{1}]});
            end
        end

        models{useOrderIndexes(i)}.grRules{j}=gprBuildRule(tokens);
    end
    
    %Add the new list of genes
    models{useOrderIndexes(i)}.rxnGeneMat=newRxnGeneMat;
    if ~isempty(nonReplaceableGenes)
        models{useOrderIndexes(i)}.genes=[allGenes{1}(unique(newGenes));strcat(oldPrefix,nonReplaceableGenes)];
    else
        models{useOrderIndexes(i)}.genes=allGenes{1}(unique(newGenes));
    end
    if isfield(models{useOrderIndexes(i)},'geneComps') && ~isempty(models{useOrderIndexes(i)}.geneComps)
        geneComps=models{useOrderIndexes(i)}.geneComps(1);
        models{useOrderIndexes(i)}.geneComps=zeros(numel(models{useOrderIndexes(i)}.genes),1);
        %Assume that all genes are in the same compartment, and this
        %compartment is specified for the first gene
        models{useOrderIndexes(i)}.geneComps(:)=geneComps;
    end
end

%Now merge the models. All information should be correct except for "or"
%complexes. A model that has lost all its reactions adds nothing to the draft
modelIds=cellfun(@(m) m.id,models,'UniformOutput',false);
hasRxns=cellfun(@(m) ~isempty(m.rxns),models);
if any(hasRxns)
    models=models(hasRxns);
end
draftModel=mergeModels(models,'metNames');

%Remove OLD_ genes that are a member of an isozyme group (an "or" group) with
%a member that is not an OLD_ gene: an isozyme without an ortholog is redundant
%when another member of its group is present. When every member of a group is an
%OLD_ gene, the last one stays for the group. The rule is parsed so that "and"
%binds tighter than "or".
for oldI=1:numel(draftModel.grRules)
    if ~contains(draftModel.grRules{oldI},'OLD_')
        continue
    end
    tkns=gprTokenize(draftModel.grRules{oldI});
    node=gprParse(tkns);
    node=gprDropOldIsozymes(node);
    draftModel.grRules{oldI}=gprRender(node,'');
end

%Apply the complex policy to the OLD_ genes left in "and" relations, and
%write each grRule without repeated genes or redundant brackets
toRemove=false(numel(draftModel.rxns),1);
for j=1:numel(draftModel.grRules)
    rule=draftModel.grRules{j};
    if isempty(rule)
        continue
    end
    if contains(rule,'OLD_') && strcmp(complexPolicy,'drop')
        draftModel.grRules{j}=gprSimplify(rule,'OLD_',true);
        toRemove(j)=isempty(draftModel.grRules{j});
    elseif contains(rule,'OLD_') && strcmp(complexPolicy,'keep')
        draftModel.grRules{j}=gprSimplify(rule,'OLD_');
        toRemove(j)=isempty(draftModel.grRules{j});
    else
        draftModel.grRules{j}=gprSimplify(rule,'');
    end
end
if any(toRemove)
    draftModel=removeReactions(draftModel,draftModel.rxns(toRemove),true,true,true);
end

%Change name of the resulting model
draftModel.id=getModelFor;
name='Generated by getModelFromHomology using ';
for i=1:numel(modelIds)
    if i<numel(modelIds)
        name=[name modelIds{i} ', '];
    else
        name=[name modelIds{i}];
    end
end
draftModel.name=name;
%The draft is a new model: the templates' version, date and description are
%not its own
draftModel=rmfield(draftModel,intersect({'version','date','description'},fieldnames(draftModel)));
if isfield(draftModel,'annotation')
    descriptive={'taxonomy','sourceUrl','note','givenName','familyName','authors','email','organization'};
    draftModel.annotation=rmfield(draftModel.annotation,intersect(descriptive,fieldnames(draftModel.annotation)));
end
if ~preserveNotes || ~isfield(draftModel,'rxnNotes')
    draftModel.rxnNotes=cell(length(draftModel.rxns),1);
    draftModel.rxnNotes(:)={'Included by getModelFromHomology'};
end
if ~preserveNotes || ~isfield(draftModel,'rxnConfidenceScores')
    draftModel.rxnConfidenceScores=NaN(length(draftModel.rxns),1);
    draftModel.rxnConfidenceScores(:)=2;
end
draftModel=deleteUnusedGenes(draftModel,0);
%Standardize grRules and notify if problematic grRules are found
[draftModel.grRules,draftModel.rxnGeneMat]=standardizeGrRules(draftModel,false);
draftModel=deleteUnusedGenes(draftModel,false);
end


function tokens=gprTokenize(rule)
% Split a GPR rule into tokens: gene IDs, "and", "or", "(", ")".
% Brackets are separated from adjacent text by whitespace before splitting.
if isempty(rule)
    tokens={};
    return
end
r=regexprep(rule,'([\(\)])',' $1 ');
r=regexprep(r,'\s+',' ');
tokens=strsplit(strtrim(r),' ');
tokens=tokens(~cellfun(@isempty,tokens));
end


function rule=gprBuildRule(tokens)
% Reconstruct a GPR rule string from a token list.
if isempty(tokens)
    rule='';
    return
end
rule=strjoin(tokens,' ');
rule=strrep(rule,'( ','(');
rule=strrep(rule,' )',')');
end


function node=gprDropOldIsozymes(node)
% Remove the OLD_ genes that are direct members of an "or" group together with
% a member that is not an OLD_ gene. A group of OLD_ genes alone keeps its last
% member.
if strcmp(node.op,'gene')
    return
end
for k=1:numel(node.kids)
    node.kids{k}=gprDropOldIsozymes(node.kids{k});
end
if strcmp(node.op,'or')
    isOld=cellfun(@(kid) strcmp(kid.op,'gene') && startsWith(kid.gene,'OLD_'),node.kids);
    if any(isOld)
        if all(isOld)
            node.kids=node.kids(end);
        else
            node.kids=node.kids(~isOld);
        end
    end
    if numel(node.kids)==1
        node=node.kids{1};
    end
end
end


function tokens=gprReplaceToken(tokens,oldGene,newGenes)
% Replace each occurrence of token oldGene with the gene(s) in newGenes.
% newGenes is a cell array; multiple genes are wrapped in parentheses and
% joined with " or ".
k=1;
while k<=numel(tokens)
    if strcmp(tokens{k},oldGene)
        if numel(newGenes)==1
            tokens{k}=newGenes{1};
            k=k+1;
        else
            seq={'('};
            for g=1:numel(newGenes)
                seq{end+1}=newGenes{g}; %#ok<AGROW>
                if g<numel(newGenes)
                    seq{end+1}='or'; %#ok<AGROW>
                end
            end
            seq{end+1}=')';
            tokens=[tokens(1:k-1),seq,tokens(k+1:end)];
            k=k+numel(seq);
        end
    else
        k=k+1;
    end
end
end


function rule=gprSimplify(rule,removePrefix,dropComplex)
% Rewrite a grRule as a tree: genes starting with removePrefix (if any) are
% dropped from their group, groups of the same operator are flattened,
% repeated genes or groups are removed, and brackets appear only around a
% group of the other operator. With dropComplex, an "and" group that loses
% a gene is removed as a whole. A rule with no gene left becomes ''.
if nargin<3
    dropComplex=false;
end
tokens=gprTokenize(rule);
if isempty(tokens)
    rule='';
    return
end
node=gprParse(tokens);
node=gprPrune(node,removePrefix,dropComplex);
if isempty(node)
    rule='';
else
    rule=gprRender(node,'');
end
end


function node=gprParse(tokens)
[node,pos]=gprParseOr(tokens,1);
if pos<=numel(tokens)
    error('RAVEN:badInput','Malformed grRule, no operator before "%s": %s',...
        tokens{pos},strjoin(tokens,' '));
end
end


function [node,pos]=gprParseOr(tokens,pos)
[node,pos]=gprParseAnd(tokens,pos);
kids={node};
while pos<=numel(tokens) && strcmpi(tokens{pos},'or')
    [node,pos]=gprParseAnd(tokens,pos+1);
    kids{end+1}=node; %#ok<AGROW>
end
if numel(kids)>1
    node=struct('op','or','gene','','kids',{kids});
end
end


function [node,pos]=gprParseAnd(tokens,pos)
[node,pos]=gprParseAtom(tokens,pos);
kids={node};
while pos<=numel(tokens) && strcmpi(tokens{pos},'and')
    [node,pos]=gprParseAtom(tokens,pos+1);
    kids{end+1}=node; %#ok<AGROW>
end
if numel(kids)>1
    node=struct('op','and','gene','','kids',{kids});
end
end


function [node,pos]=gprParseAtom(tokens,pos)
if pos>numel(tokens)
    error('Malformed grRule: it ends with an operator');
end
if strcmp(tokens{pos},'(')
    [node,pos]=gprParseOr(tokens,pos+1);
    if pos>numel(tokens) || ~strcmp(tokens{pos},')')
        error('Malformed grRule: unbalanced brackets');
    end
    pos=pos+1;
else
    node=struct('op','gene','gene',tokens{pos},'kids',{{}});
    pos=pos+1;
end
end


function node=gprPrune(node,removePrefix,dropComplex)
if strcmp(node.op,'gene')
    if ~isempty(removePrefix) && startsWith(node.gene,removePrefix)
        node=[];
    end
    return
end
kids={};
seen={};
for k=1:numel(node.kids)
    kid=gprPrune(node.kids{k},removePrefix,dropComplex);
    if isempty(kid)
        if dropComplex && strcmp(node.op,'and')
            node=[];
            return
        end
        continue
    end
    if strcmp(kid.op,node.op)
        parts=kid.kids;
    else
        parts={kid};
    end
    for m=1:numel(parts)
        key=gprRender(parts{m},node.op);
        if ~ismember(key,seen)
            seen{end+1}=key; %#ok<AGROW>
            kids{end+1}=parts{m}; %#ok<AGROW>
        end
    end
end
if isempty(kids)
    node=[];
elseif numel(kids)==1
    node=kids{1};
else
    node.kids=kids;
end
end


function rule=gprRender(node,parentOp)
if strcmp(node.op,'gene')
    rule=node.gene;
    return
end
parts=cellfun(@(k) gprRender(k,node.op),node.kids,'UniformOutput',false);
rule=strjoin(parts,[' ' node.op ' ']);
if ~isempty(parentOp) && ~strcmp(parentOp,node.op)
    rule=['(' rule ')'];
end
end
