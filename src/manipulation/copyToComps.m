function model=copyToComps(model,toComps,varargin)
% copyToComps  Copy reactions to new compartment(s).
%
% Parameters
% ----------
% model : struct
%     a model structure.
% toComps : cell
%     cell array of compartment ids. An id that is not in model.comps is added as a
%     new compartment (see compNames and compOutside).
%
% Name-Value Arguments
% --------------------
% rxns : cell or logical or double
%     a cell array of reaction ids, a logical vector with one element per reaction of
%     the model, or a vector of reaction indexes to copy (default model.rxns).
%     An empty cell array or mask selects none.
% deleteOriginal : logical
%     true to remove the original reactions, which moves the reactions (default false).
% compNames : cell
%     cell array of compartment names. Used when new compartments are added
%     (default toComps).
% compOutside : cell
%     cell array with the id (as in comps) of the compartment that surrounds each new
%     compartment. Used when new compartments are added (default all {''}).
%
% Returns
% -------
% model : struct
%     an updated model structure.
%
% Examples
% --------
%     model=copyToComps(model,toComps,rxns,deleteOriginal,compNames,compOutside);
%
% Notes
% -----
% New reactions and metabolites have the ids "id_toComps(i)". A reaction that only moves
% metabolites between compartments has no net reaction within one compartment. It is not
% copied, and a warning lists it.

p=parseRAVENargs(varargin, {'rxns',[]; 'deleteOriginal',false; 'compNames',[]; 'compOutside',[]});
toComps=convertCharArray(toComps);
rxns=p.rxns;
if isequal(rxns,[])
    rxns=model.rxns;
elseif ~islogical(rxns) && ~isnumeric(rxns)
    rxns=convertCharArray(rxns);
end
deleteOriginal=p.deleteOriginal;
compNames=p.compNames;
if isempty(compNames)
    compNames=toComps;
else
    compNames=convertCharArray(compNames);
end
compOutside=p.compOutside;
if isempty(compOutside)
    % Default is {''} for every new compartment, not '': compOutside(i)
    % below indexes into it once per new compartment, which a bare ''
    % cannot support.
    compOutside=repmat({''},size(compNames));
else
    compOutside=convertCharArray(compOutside);
    if length(compOutside) ~= length(compNames)
        error('compOutside and compNames should be of equal size.');
    end
end

originalID=model.id;
originalName=model.name;

rxns=getIndexes(model,rxns,'rxns');

for i=1:numel(toComps)
    %Check if the compartment exists, otherwise add it
    [I,J]=ismember(toComps(i),model.comps);
    if I==false
        newComp=struct('comps',{toComps(i)},'compNames',{compNames(i)});
        if isfield(model,'compOutside')
            newComp.compOutside=compOutside(i);
        end
        model=appendEntries(model,'comp',newComp);
        J=numel(model.comps);
    end
    %Copy the reactions by making a model structure with only them, then
    %change the localization, and finally merge with the original model
    modelToAdd=removeReactions(model,setdiff(1:numel(model.rxns),rxns),true,true);
    %The copies of a metabolite in several compartments are one metabolite in
    %the new compartment
    [~,~,sameName]=unique(modelToAdd.metNames,'stable');
    netS=sparse(sameName,(1:numel(sameName))',1)*modelToAdd.S;
    isTransport=any(modelToAdd.S,1) & ~any(netS,1);
    if any(isTransport)
        EM=['The following reactions only move metabolites between compartments and are not copied to ' toComps{i} ':'];
        warning('RAVEN:warning','%s',ravenList(EM,modelToAdd.rxns(isTransport)));
        modelToAdd=removeReactions(modelToAdd,find(isTransport),true,true);
    end
    if isempty(modelToAdd.rxns)
        continue
    end
    modelToAdd.rxns=strcat(modelToAdd.rxns,'_',toComps(i));
    modelToAdd.mets=strcat(modelToAdd.mets,'_',toComps(i));
    for f={'comps','compNames','compOutside','compMiriams'}
        if isfield(modelToAdd,f{1})
            modelToAdd.(f{1})=modelToAdd.(f{1})(J);
        end
    end
    modelToAdd.metComps=ones(numel(modelToAdd.mets),1);
    if isfield(modelToAdd,'rxnComps')
        modelToAdd.rxnComps=ones(numel(modelToAdd.rxns),1);
    end
    for f={'metFrom','rxnFrom','geneFrom'}
        if isfield(modelToAdd,f{1})
            modelToAdd=rmfield(modelToAdd,f{1});
        end
    end

    %Merge the models
    nOldRxns=numel(model.rxns);
    model=mergeModels({model;modelToAdd},'metNames',[],true);
    if isfield(model,'equations') && numel(model.rxns)>nOldRxns
        newRxns=nOldRxns+1:numel(model.rxns);
        model.equations(newRxns)=constructEquations(model,newRxns);
    end
end

if deleteOriginal==true
    model=removeReactions(model,rxns,true,true,true); %Also delete unused compartments
end

model.id=originalID;
model.name=originalName;
end
