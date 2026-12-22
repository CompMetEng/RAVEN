function model=addRxnsGenesMets(model,sourceModel,rxns,varargin)
% addRxnsGenesMets  Copy reactions from a source model into another model.
%
% Copies reactions from a source model to a draft model, together with their new
% metabolites and genes and the annotation of all of these (the fields that the
% source model has). Reactions that are already in the draft
% model are skipped.
%
% The draft model and the source model must follow the same metabolite and compartment
% naming convention, because metabolites are matched only by metaboliteName[compartment].
% The function can copy additional reactions from a source model to a draft model that
% getModelFromHomology created from the same models.
%
% Parameters
% ----------
% model : struct
%     the draft model that receives the reactions.
% sourceModel : struct
%     the model that the reactions and metabolites are copied from.
% rxns : cell or char
%     reaction ids from the source model. A string adds one reaction.
%
% Name-Value Arguments
% --------------------
% addGene : logical or char or cell
%     three options (default false):
%
%     - false : no genes are annotated to the new reactions
%     - true : grRules are copied from the sourceModel and new genes are
%       added when required
%     - string or cell array : the grRules of the new reactions, as one string for all
%       reactions or a cell array with one rule per reaction in rxns, and new genes are
%       added when required
% rxnNote : cell or char
%     strings that explain why the reactions were copied, stored in rxnNotes of the new
%     reactions. A string applies the same note to every new reaction
%     (default "Added via addRxnsGenesMets()").
% confidence : double
%     integer confidence score for all new reactions, following
%     doi:10.1038/nprot.2009.203 (default 0):
%
%     - 4 : biochemical data: direct evidence from enzyme assays
%     - 3 : genetic data: knockout/-in or overexpression analysis
%     - 2 : physiological data: indirect evidence, for example secretion products
%       or defined medium requirement; sequence data: genome annotation
%     - 1 : modelling data: required for a functional model, hypothetical
%       reaction
%     - 0 : no evidence
%
% Returns
% -------
% model : struct
%     an updated model structure.
%
% Examples
% --------
%     newModel = addRxnsGenesMets(model, sourceModel, rxns, addGene, ...
%                                 rxnNote, confidence);

p=parseRAVENargs(varargin, {'addGene',false; 'rxnNote',[]; 'confidence',0});
if ~isnumeric(p.confidence)
    error('RAVEN:badInput','confidence score must be numeric');
end
rxns=reshape(convertCharArray(rxns),[],1);
if isempty(p.rxnNote)
    rxnNote={'Added via addRxnsGenesMets()'};
else
    rxnNote=convertCharArray(p.rxnNote);
end
if isscalar(rxnNote)
    rxnNote=repmat(rxnNote,numel(rxns),1);
end
addGene=p.addGene;
hasRules=~islogical(addGene) && ~isnumeric(addGene);
if hasRules
    addGene=convertCharArray(addGene);
    if isscalar(addGene)
        addGene=repmat(addGene,numel(rxns),1);
    end
    if numel(addGene)~=numel(rxns)
        error('RAVEN:badInput','addGene must be true, false, one grRule or one grRule per reaction');
    end
end

% Obtain indexes of reactions in source model
[isPresent,oldRxn]=ismember(rxns,model.rxns);
isNew=~isPresent;
rxns=rxns(isNew);
if isempty(rxns)
    error('RAVEN:badInput','All reactions are already in the model.');
elseif any(isPresent)
    fprintf('The following reactions were already present in the model and will not be added:\n')
    %Reaction ids are arbitrary text and may contain "%"; print as
    %literal data rather than as an fprintf format string.
    fprintf('%s\n', strjoin(model.rxns(oldRxn(isPresent)),newline))
end

[~, rxnIdx]=ismember(rxns,sourceModel.rxns); % Get rxnIDs
if any(rxnIdx==0)
    error('RAVEN:badInput', '%s', ravenList('The following reaction IDs could not be found in the source model:', rxns(rxnIdx==0)));
end

% Match the metabolites by metNames[comps], and add the ones that are missing
metIdx=find(any(sourceModel.S(:,rxnIdx),2));
sourceNames=nameAndComp(sourceModel);
isPresent=ismember(sourceNames(metIdx),nameAndComp(model));
if any(isPresent)
    fprintf('\nThe following metabolites were already present in the model and will not be added:\n')
    fprintf('%s\n', strjoin(sourceNames(metIdx(isPresent)),newline))
end
newIdx=metIdx(~isPresent);
[~,first]=unique(sourceNames(newIdx),'stable');
newIdx=newIdx(first);
if ~isempty(newIdx)
    fprintf('\nThe following metabolites will be added to the model:\n')
    fprintf('%s\n', strjoin(sourceNames(newIdx),newline))
    for f={'mets','metNames','metFormulas','metCharges','metMiriams','metNotes','inchis','metSmiles','metDeltaG'}
        if isfield(sourceModel,f{1})
            metsToAdd.(f{1})=sourceModel.(f{1})(newIdx);
        end
    end
    metsToAdd.compartments=sourceModel.comps(sourceModel.metComps(newIdx));
    model=addMets(model,metsToAdd);
end
fprintf('\nNumber of metabolites added to the model:\n%d\n',numel(newIdx))

% Add new genes, with the annotation of the source model
rxnToAdd=struct();
if hasRules
    rxnToAdd.grRules=addGene(isNew);
elseif addGene && isfield(sourceModel,'grRules')
    rxnToAdd.grRules=sourceModel.grRules(rxnIdx);
end
if isfield(rxnToAdd,'grRules') && isfield(sourceModel,'genes')
    ruleGenes=getGenesFromGrRules(rxnToAdd.grRules);
    if isfield(model,'genes')
        ruleGenes=setdiff(ruleGenes,model.genes);
    end
    [inSource,geneIdx]=ismember(ruleGenes,sourceModel.genes);
    if any(inSource)
        for f={'genes','geneShortNames','proteins','geneMiriams'}
            if isfield(sourceModel,f{1})
                genesToAdd.(f{1})=sourceModel.(f{1})(geneIdx(inSource));
            end
        end
        model=addGenesRaven(model,genesToAdd);
    end
end

% Add new reactions, with the coefficients of the source model
[~,metMap]=ismember(sourceNames(metIdx),nameAndComp(model));
rxnToAdd.mets=cell(numel(rxnIdx),1);
rxnToAdd.stoichCoeffs=cell(numel(rxnIdx),1);
for i=1:numel(rxnIdx)
    coefficients=sourceModel.S(metIdx,rxnIdx(i));
    used=find(coefficients);
    rxnToAdd.mets{i}=model.mets(metMap(used));
    rxnToAdd.stoichCoeffs{i}=full(coefficients(used));
end
for f={'rxns','rxnNames','lb','ub','rxnDeltaG','subSystems','eccodes','rxnMiriams','rxnReferences','pwys','spontaneous'}
    if isfield(sourceModel,f{1})
        rxnToAdd.(f{1})=sourceModel.(f{1})(rxnIdx);
    end
end
rxnToAdd.rxnNotes=rxnNote(isNew);
rxnToAdd.rxnConfidenceScores=zeros(numel(rxnIdx),1);
rxnToAdd.rxnConfidenceScores(:)=p.confidence;
model=addRxns(model,rxnToAdd,1,'',false,true);
model.rev(end-numel(rxnIdx)+1:end)=sourceModel.rev(rxnIdx);

fprintf('\nNumber of reactions added to the model:\n%d\n',numel(rxnIdx))
end

function names=nameAndComp(model)
names=strcat(model.metNames,'[',model.comps(model.metComps),']');
end
