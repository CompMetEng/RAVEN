function [model, removedRxns, idxDuplRxns]=replaceMets(model,metabolite,replacement,varargin)
% replaceMets  Replace a metabolite with another already in the model.
%
% Replaces the name and annotation (formula, miriams, charge, deltaG, InChI
% and SMILES) of a metabolite with those of a replacement metabolite that is
% already in the model. If this results in duplicate metabolites, the S matrix
% is updated to use one of them. With identifiers true the replacement
% metabolite is kept; by name, the metabolite with the lowest index among those
% of the same name and compartment is kept. Names that differ only in upper or
% lower case are different metabolites (CO and Co). At the end, contractModel is run to remove
% duplicate reactions that this creates.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% metabolite : char
%     name of the metabolite to be replaced (its identifier if identifiers is
%     true).
% replacement : char
%     name of the replacement metabolite (its identifier if identifiers is
%     true).
%
% Name-Value Arguments
% --------------------
% verbose : logical
%     whether to print the ids of reactions that involve the replaced
%     metabolite (default false).
% identifiers : logical
%     true if 'metabolite' and 'replacement' are metabolite identifiers,
%     false if they are metabolite names (default false).
%
% Returns
% -------
% model : struct
%     model structure with the selected metabolites replaced.
% removedRxns : cell
%     ids of the duplicate reactions that contractModel removed.
% idxDuplRxns : cell
%     one entry per reaction of the returned model, with the ids of the duplicates
%     removed into that reaction, separated by semicolons (see contractModel).
%
% Examples
% --------
%     [model, removedRxns, idxDuplRxns] = replaceMets(model, metabolite, ...
%         replacement, verbose);
%
% Notes
% -----
% The function applies to a model that contains both 'oxygen' and 'o2' as
% metabolite names. If 'oxygen' and 'o2' are identifiers, 'identifiers' is
% set to true.

metabolite=char(metabolite);
replacement=char(replacement);

p=parseRAVENargs(varargin, {'verbose',false; 'identifiers',false});
verbose=p.verbose;
if isempty(verbose)
    verbose=false;
end
identifiers=p.identifiers;

% Find occurence of replacement metabolites. Annotation will be taken from
% first metabolite found.
if identifiers
    repIdx = find(strcmp(replacement,model.mets));
else
    repIdx = find(strcmp(replacement,model.metNames));
end
if isempty(repIdx)
    error('The replacement metabolite cannot be found in the model.');
end
% Captured by id, not position: idxDelete below removes rows, which would
% otherwise shift repIdx out from under the metabolite it is meant to name
repMetIds = model.mets(repIdx);

% Change name and information from metabolite to replacement metabolite
if identifiers
    metIdx = find(strcmp(metabolite,model.mets));
else
    metIdx = find(strcmp(metabolite,model.metNames));
end
if isempty(metIdx)
    error('The to-be-replaced metabolite cannot be found in the model.');
end

% Either of the two rows can be the one that survives the merge: with identifiers the
% replacement stays, by name the replaced metabolite is renamed and stays while the
% replacement's row is deleted below. Both ids are kept so that contractModel is
% restricted to the metabolite that is left.
repMetIds = [repMetIds; model.mets(metIdx)];

if verbose==true
    rxnsWithMet = find(any(model.S(metIdx,:),1));
    fprintf('\n\nThe following reactions contain the to-be-replaced metabolite as reactant:\n')
    %Reaction ids are arbitrary text and may contain "%"; print as
    %literal data rather than as an fprintf format string.
    fprintf('%s\n', strjoin(model.rxns(rxnsWithMet),newline))
end

for f={'metNames','metFormulas','metMiriams','metCharges','metDeltaG','inchis','metSmiles'}
    if isfield(model,f{1})
        model.(f{1})(metIdx) = model.(f{1})(repIdx(1));
    end
end

if identifiers
    % Add rather than overwrite: a reaction where the replacement
    % metabolite is already itself a participant must keep that
    % contribution, not have it clobbered by the replaced metabolite's
    model.S(repIdx,:) = model.S(repIdx,:) + model.S(metIdx,:);
    idxDelete = metIdx;
else
    % Merge all metabolites with the replacement name in the same compartment
    % into the first of them
    idxDelete = [];
    metCompsN = strcat(model.metNames,'[',model.comps(model.metComps),']');
    for name = unique(metCompsN(repIdx),'stable')'
        sameMet = find(strcmp(name{1},metCompsN));
        model.S(sameMet(1),:) = sum(model.S(sameMet,:),1);
        idxDelete = [idxDelete; sameMet(2:end)]; %#ok<AGROW>
    end
end
model = removeMets(model,idxDelete);

% This could now have created duplicate reactions. Contract model.
% repIdx may point past the end, or at the wrong row, once idxDelete has
% shifted things above; re-resolve the metabolite that is left by id. An empty
% list must not reach contractModel, which would then check every reaction.
% distReverse is passed by name rather than positionally as [], which
% parseRAVENargs would take literally instead of falling back to its
% documented default of true.
removedRxns = {};
idxDuplRxns = {};
repIdx = find(ismember(model.mets, repMetIds));
if ~isempty(repIdx)
    [model, removedRxns, idxDuplRxns] = contractModel(model,'mets',repIdx);
end
end
