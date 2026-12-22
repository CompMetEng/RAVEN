function model=mergeModels(models,varargin)
% mergeModels  Merge models into one model structure.
%
% Merges models into one model structure. Reactions are added without a check for
% duplicate reactions, so duplicates can appear. A reaction id that already exists in
% the merged model is renamed by appending "_" and the id of its source model.
% Metabolites are matched by name and compartment (metaboliteName[comp]) and genes by
% name.
%
% Parameters
% ----------
% models : cell
%     a cell array with model structures.
%
% Name-Value Arguments
% --------------------
% metParam : char
%     the metabolite field used for matching: "metNames" (name and compartment) or
%     "mets" (id) (default "metNames").
% supressWarnings : logical
%     true to suppress warnings (default false).
% copyToComps : logical
%     internal flag set by copyToComps when it calls mergeModels to duplicate a model into
%     a new compartment. Left at the default when calling mergeModels directly
%     (default false).
%
% Returns
% -------
% model : struct
%     the merged model structure. In addition to the usual fields, it has the fields
%     rxnFrom, metFrom and geneFrom, which hold the id of the model that each reaction,
%     metabolite and gene was taken from. If a model already has these fields, its
%     entries are not modified. A field that only some of the models have gets the default
%     value of ravenModelFields for the others (the first compartment for rxnComps and
%     geneComps). The b values of added metabolites are 0, and the field
%     equations is left out. Models without genes are allowed.
%
% Examples
% --------
%     model = mergeModels(models);

p=parseRAVENargs(varargin, {'metParam',"metNames"; 'supressWarnings',false; 'copyToComps',false});
metParam=p.metParam;
supressWarnings=p.supressWarnings;
copyToComps=p.copyToComps;

metParam = char(metParam);
if ~any(strcmpi(metParam,{'metNames','mets'}))
    error('RAVEN:badInput','metParam must be "metNames" or "mets", got "%s".',metParam)
end

%Just return the model
if numel(models)<=1
    model=models{1};
    return;
end

%Note the source of all entries that do not have one yet
if ~copyToComps
    fromFields={'rxnFrom','rxns'; 'metFrom','mets'; 'geneFrom','genes'};
    for i=1:numel(models)
        for j=1:size(fromFields,1)
            if isfield(models{i},fromFields{j,2}) && ~isfield(models{i},fromFields{j,1})
                models{i}.(fromFields{j,1})=repmat({models{i}.id},numel(models{i}.(fromFields{j,2})),1);
            end
        end
    end
end

%The equations can name metabolites by ids that the merged model does not have.
%copyToComps writes those of the new reactions itself
if ~copyToComps
    for i=1:numel(models)
        if isfield(models{i},'equations')
            models{i}=rmfield(models{i},'equations');
        end
    end
end

%Add new functionality in the order specified in models
model=models{1};
model.id='MERGED';
model.name='';
%Calculated from the merged grRules below
if isfield(model,'rxnGeneMat')
    model=rmfield(model,'rxnGeneMat');
end

for i=2:numel(models)
    toAdd=models{i};
    nOldRxns=numel(model.rxns);

    %Ids have to be unique
    [toAdd.rxns,renamed]=renameTaken(toAdd.rxns,model.rxns,toAdd.id);
    if ~isempty(renamed) && supressWarnings==false
        EM=['The following reaction IDs in ' toAdd.id ' are already present in the model and were renamed:'];
        warning('RAVEN:warning', '%s', ravenList(EM, renamed));
        fprintf('\n');
    end

    %Metabolites are the same if they share the name and compartment id, or
    %the metabolite id, depending on metParam
    oldKeys=metKeys(model,metParam);
    newKeys=metKeys(toAdd,metParam);

    %Add the new compartments, and translate the compartment indexes
    newComps=find(~ismember(toAdd.comps,model.comps));
    if ~isempty(newComps)
        if isfield(toAdd,'compNames') && isfield(model,'compNames')
            [isConflicting, position]=ismember(toAdd.compNames(newComps),model.compNames);
            if any(isConflicting)
                EM=['The following compartment IDs in ' toAdd.id ' are already present in the model but with another name. They have to be renamed'];
                error('RAVEN:badInput', '%s', ravenList(EM, model.comps(position(isConflicting))));
            end
        end
        model=appendEntries(model,'comp',pickEntries(toAdd,'comp',newComps));
    end
    [~, compMap]=ismember(toAdd.comps,model.comps);
    for f={'metComps','rxnComps','geneComps'}
        if isfield(toAdd,f{1})
            isIndex=toAdd.(f{1})>=1 & toAdd.(f{1})<=numel(compMap);
            toAdd.(f{1})(isIndex)=compMap(toAdd.(f{1})(isIndex));
        end
    end

    %Add the new metabolites. Those that occur several times in toAdd are added once
    [~, first]=unique(newKeys,'stable');
    metsToAdd=first(~ismember(newKeys(first),oldKeys));
    [~, metIndexes]=ismember(newKeys,[oldKeys;newKeys(metsToAdd)]);
    metEntries=pickEntries(toAdd,'met',metsToAdd);
    [metEntries.mets,renamed]=renameTaken(metEntries.mets,model.mets,toAdd.id);
    if ~isempty(renamed) && supressWarnings==false
        EM=['The following metabolite IDs in ' toAdd.id ' are already present in the model and were renamed:'];
        warning('RAVEN:warning', '%s', ravenList(EM, renamed));
    end
    model=appendEntries(model,'met',metEntries);

    %Add the reactions
    model=appendEntries(model,'rxn',toAdd);
    [row, column, coefficient]=find(toAdd.S);
    metIndexes=metIndexes(:);
    newS=sparse(metIndexes(row(:)),column(:),coefficient(:),numel(model.mets),numel(toAdd.rxns));
    model.S=[model.S(:,1:nOldRxns) newS];

    %Add the new genes
    if isfield(toAdd,'genes')
        if ~isfield(model,'genes')
            model.genes=cell(0,1);
        end
        [~, first]=unique(toAdd.genes(:),'stable');
        genesToAdd=first(~ismember(toAdd.genes(first),model.genes));
        model=appendEntries(model,'gene',pickEntries(toAdd,'gene',genesToAdd));
    end
end

%Fix grRules and reconstruct rxnGeneMat
if isfield(model,'genes')
    if ~isfield(model,'grRules')
        model.grRules=repmat({''},numel(model.rxns),1);
    end
    [model.grRules,model.rxnGeneMat]=standardizeGrRules(model,true);
end
%Flatten subSystems if possible
if isfield(model,'subSystems')
    if ~isempty(model.subSystems) && all(cellfun(@(x) iscell(x) && isscalar(x), model.subSystems))
        model.subSystems = vertcat(model.subSystems{:});
    end
end
end

function keys=metKeys(model,metParam)
if isempty(model.mets)
    keys=cell(0,1);
elseif strcmpi(metParam,'mets')
    keys=model.mets(:);
else
    keys=reshape(strcat(model.metNames,'[',model.comps(model.metComps),']'),[],1);
end
end

function entries=pickEntries(model,type,indexes)
%The values of the given entries in all fields of one entity type
entries=struct();
reg=ravenModelFields();
for f={reg(strcmp({reg.type},type)).name}
    if isfield(model,f{1})
        entries.(f{1})=model.(f{1})(indexes);
    end
end
end

function [ids,renamed]=renameTaken(ids,existing,suffix)
%Append "_suffix" to the ids that exist already, and a number if that is taken as well
taken=find(ismember(ids,existing));
renamed=cell(numel(taken),1);
if isempty(taken)
    return
end
newIds=strcat(ids(taken),'_',suffix);
newIds=newIds(:);
[~, first]=unique(newIds,'stable');
isClashing=true(numel(newIds),1);
isClashing(first)=false;
isClashing=isClashing | ismember(newIds,[existing(:);ids(:)]);
for i=find(isClashing)'
    k=2;
    base=newIds{i};
    while any(strcmp([base '_' num2str(k)],[existing(:);ids(:);newIds]))
        k=k+1;
    end
    newIds{i}=[base '_' num2str(k)];
end
for i=1:numel(taken)
    renamed{i}=['Old: ' ids{taken(i)} ' New: ' newIds{i}];
end
ids(taken)=newIds;
end
