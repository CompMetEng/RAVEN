function [model, addedRxns]=addTransport(model,fromComp,toComps,varargin)
% addTransport  Add transport reactions between compartments.
%
% The function builds the stoichiometric columns directly from the metabolite names,
% without the equation parsing of addRxns, which makes it faster for adding transport
% reactions. New reaction names
% have the format "metaboliteName transport, fromCompName-toCompName", where the
% compartment names are the entries of model.compNames. New reaction ids are numbered
% sequentially with the prefix tr_ (tr_0001, tr_0002, ...).
%
% Parameters
% ----------
% model : struct
%     a model structure.
% fromComp : char
%     the id of the compartment to transport from. Must match one entry of model.comps.
% toComps : cell
%     the ids of the compartments to transport to. Each must match an entry of
%     model.comps. fromComp itself is left out with a warning.
%
% Name-Value Arguments
% --------------------
% metNames : cell
%     the metabolite names to add transport for (default all metabolites
%     in fromComp). An empty cell array selects none.
% isRev : logical
%     true if the transport reactions should be reversible (default true).
% onlyToExisting : logical
%     true to add transport of a metabolite only if the metabolite exists in the target
%     compartment. If false, the missing metabolites are first added with addMets
%     (default true).
% prefix : char
%     prefix of the reaction ids (default "tr_").
%
% Returns
% -------
% model : struct
%     updated model structure.
% addedRxns : cell
%     ids of the added reactions.
%
% Examples
% --------
%     [model, addedRxns] = addTransport(model, fromComp, toComps, ...
%                          metNames, isRev, onlyToExisting, prefix);

fromComp=char(fromComp);
fromID=find(strcmp(model.comps,fromComp));
if ~isscalar(fromID)
    EM='fromComps must have exactly one match in model.comps';
    error('RAVEN:badInput', '%s', EM);
end
toComps=convertCharArray(toComps);
isFrom=strcmp(toComps,fromComp);
if any(isFrom)
    warning('RAVEN:warning','fromComp "%s" is also in toComps. It is left out.',fromComp);
    toComps(isFrom)=[];
end
[I, toIDs]=ismember(toComps,model.comps);
if ~all(I)
    EM='All compartments in toComps must have a match in model.comps';
    error('RAVEN:badInput', '%s', EM);
end
p=parseRAVENargs(varargin, {'metNames',[]; 'isRev',true; 'onlyToExisting',true; 'prefix','tr_'});
isRev=p.isRev;
onlyToExisting=p.onlyToExisting;
prefix=char(p.prefix);
if isequal(p.metNames,[])
    %Find all metabolites in fromComp
    metNames=model.metNames(model.metComps==fromID);
elseif isempty(p.metNames)
    metNames=cell(0,1);
else
    metNames=convertCharArray(p.metNames);
end
%Normalise to a column vector regardless of the orientation the caller
%passed metNames in (e.g. a literal {'a','b','c'} is a row): everything
%derived from it below is concatenated against model fields, which are
%always columns.
metNames=metNames(:);

%Check that the names are unique
if numel(unique(metNames))~=numel(metNames)
    error('RAVEN:badInput', '%s', 'Not all metabolite names are unique');
end

%Get the indexes of the mets in fromComp
I=find(model.metComps==fromID);
[J, K]=ismember(metNames,model.metNames(I));
if ~all(J)
    EM='Not all metabolites in metNames exist in fromComp';
    error('RAVEN:badInput', '%s', EM);
end
fromMets=I(K); %These are the ids of the metabolites to transport. The order corresponds to metNames
addedRxns={};
%Loop through and add for each compartment in toComps
for i=1:numel(toComps)
    fromMetsInComp=fromMets; %If onlyToExisting==true then not all mets are transported to each compartment
    %Get the indexes of the mets in the compartment
    I=find(model.metComps==toIDs(i));
    [J, K]=ismember(metNames,model.metNames(I));
    if onlyToExisting==true || all(J)
        toMets=I(K(J)); %Only look at the existing ones
        fromMetsInComp=fromMetsInComp(J);
        namesInComp=metNames(J); %Matches fromMetsInComp/toMets below
    else
        %This is if not all metabolites exist in the target compartment,
        %and they should be added
        metsToAdd.metNames=metNames(J==0);
        metsToAdd.compartments=toComps{i};
        model=addMets(model,metsToAdd);

        %Redo the mapping when all mets are there. A bit lazy, but it is
        %fast anyways
        I=find(model.metComps==toIDs(i));
        [~, K]=ismember(metNames,model.metNames(I));
        toMets=I(K); %All are guaranteed to be found now
        namesInComp=metNames; %All requested metabolites now exist
    end
    
    nRxns=numel(toMets);
    nOldRxns=numel(model.rxns);
    if nRxns==0
        continue
    end
    lb=-inf;
    ub=inf;
    if isfield(model,'annotation') && isfield(model.annotation,'defaultLB')
        lb=model.annotation.defaultLB;
    end
    if isfield(model,'annotation') && isfield(model.annotation,'defaultUB')
        ub=model.annotation.defaultUB;
    end

    rxnsToAdd=struct();
    rxnsToAdd.rxns=generateNewIds(model,'rxns',prefix,nRxns);
    rxnsToAdd.rxnNames=strcat(namesInComp(:), {' transport, '}, model.compNames(fromID), '-', model.compNames(toIDs(i)));
    rxnsToAdd.lb=zeros(nRxns,1);
    if isRev==true
        rxnsToAdd.lb(:)=lb;
    end
    rxnsToAdd.ub=repmat(ub,nRxns,1);
    rxnsToAdd.rev=repmat(double(isRev==true),nRxns,1);
    if isfield(model,'subSystems')
        if isRev==true
            subSystem=['Transport between ' fromComp ' and ' toComps{i}];
        else
            subSystem=['Transport from ' fromComp ' to ' toComps{i}];
        end
        rxnsToAdd.subSystems=repmat({subSystem},nRxns,1);
    end
    addedRxns=[addedRxns; rxnsToAdd.rxns]; %#ok<AGROW>

    model=appendEntries(model,'rxn',rxnsToAdd);
    newS=sparse([fromMetsInComp(:);toMets(:)],[1:nRxns 1:nRxns]',repelem([-1;1],nRxns),numel(model.mets),nRxns);
    model.S=[model.S(:,1:nOldRxns) newS];
    if isfield(model,'equations')
        newRxns=nOldRxns+1:nOldRxns+nRxns;
        model.equations(newRxns)=constructEquations(model,newRxns);
    end
    if isfield(model,'rxnComps')
        fprintf('NOTE: The added transport reactions will be added to the first compartment\n');
    end
end
end
