function [addedRxns, newModel, cannotConnect] = gapFillFastLP(model, universalModel, varargin)
% gapFillFastLP  LP-based gap-filling (fastGapFill).
%
% Merges the draft model with a universal reaction database, then for each
% blocked draft reaction calls an LP subroutine (FASTCORE) to
% find the minimum set of database reactions that makes the blocked reaction
% carry flux. The union of all activated database reactions across all blocked
% reactions is returned as addedRxns. A draft reaction that already carries
% flux in the solution for an earlier one is not solved again.
%
% Based on fastGapFill (Thiele et al. 2014, PLoS Comput Biol 10:e1003515).
%
% Parameters
% ----------
% model : struct
%     draft RAVEN model to be gap-filled.
% universalModel : struct
%     universal reaction database (RAVEN model), for example built with
%     getKEGGModelForOrganism with broad scope.
%
% Name-Value Arguments
% --------------------
% epsilon : double
%     minimum flux threshold for a reaction to be considered active
%     (default 1e-4).
% verbose : logical
%     true to print progress messages (default true).
%
% Returns
% -------
% addedRxns : cell
%     reaction IDs from universalModel that should be added to rescue
%     blocked reactions.
% newModel : struct
%     copy of model with addedRxns, and their metabolites and genes,
%     incorporated.
% cannotConnect : cell
%     IDs of blocked draft reactions that remain blocked after merging with
%     the full universalModel (the database cannot rescue them).
%
% See also
% --------
% gapFillFastCore, gapFillMILP, fillGaps

% ---- Parse optional arguments ----
p = inputParser();
addParameter(p, 'epsilon', 1e-4,   @isnumeric);
addParameter(p, 'verbose', true,   @islogical);
parse(p, varargin{:});
epsilon = p.Results.epsilon;
verbose = p.Results.verbose;

% ---- Initialise outputs ----
addedRxns    = {};
cannotConnect = {};
newModel     = model;

% ---- Identify blocked reactions in the draft model ----
blocked = find(~haveFlux(model, epsilon));
if isempty(blocked)
    if verbose
        fprintf('gapFillFastLP: all reactions carry flux; nothing to repair.\n');
    end
    return;
end
nBlocked = numel(blocked);
if verbose
    fprintf('gapFillFastLP: %d blocked reaction(s) found in draft model.\n', nBlocked);
end

% ---- Merge draft + universal database ----
mergedModel = mergeModels({model; universalModel});

% For each draft reaction, find its position in the merged model.
[inMerged, draftPosInMerged] = ismember(model.rxns, mergedModel.rxns);
if any(~inMerged)
    warning('gapFillFastLP: %d draft reaction(s) not found in merged model — skipped.', sum(~inMerged));
end

% ---- Determine which blocked reactions can carry flux in the merged model ----
mergedHasFlux = haveFlux(mergedModel, epsilon);
draftCanCarry = mergedHasFlux(draftPosInMerged);   % indexed by draft position

% Blocked reactions that still cannot carry flux even with the full DB.
blockedCanCarry = draftCanCarry(blocked);
cannotConnectIdx = blocked(~blockedCanCarry);
cannotConnect    = model.rxns(cannotConnectIdx);
rescuable        = blocked(blockedCanCarry);

if verbose && ~isempty(cannotConnect)
    fprintf('gapFillFastLP: %d reaction(s) cannot be rescued by the universal database.\n', ...
        numel(cannotConnect));
end

if isempty(rescuable)
    if verbose
        fprintf('gapFillFastLP: no rescuable blocked reactions; nothing to add.\n');
    end
    return;
end
if verbose
    fprintf('gapFillFastLP: %d/%d blocked reaction(s) are rescuable.\n', ...
        numel(rescuable), nBlocked);
end

% ---- For each rescuable blocked reaction, run the LP subroutine ----
% Accumulate which merged-model reactions are activated.
isUniversal   = ~ismember(mergedModel.rxns, model.rxns);
candidateSet  = false(numel(mergedModel.rxns), 1);
% The model is split into irreversible reactions once; only the bounds differ
% between the LPs
[irrevModel, matchRev, ~, irrev2rev] = convertToIrrev(mergedModel);

nSkipped = 0;
for i = 1:numel(rescuable)
    coreIdxInMerged = draftPosInMerged(rescuable(i));
    if coreIdxInMerged == 0
        nSkipped = nSkipped + 1;
        continue;
    end

    if candidateSet(coreIdxInMerged)
        continue;
    end

    % Force the forward copy, and the reverse copy if that is infeasible. The
    % other copy is closed, since the two could cycle without the network
    copies = [coreIdxInMerged, matchRev(coreIdxInMerged)];
    copies = copies(copies > 0);
    for copy = copies
        directedModel = irrevModel;
        directedModel.ub(setdiff(copies, copy)) = 0;
        active = gapFillFastCore(directedModel, copy, epsilon);
        if any(active)
            break;
        end
    end

    if any(active)
        candidateSet(irrev2rev(active)) = true;
    else
        nSkipped = nSkipped + 1;
        if verbose
            fprintf('gapFillFastLP: LP infeasible for %s; skipping.\n', model.rxns{rescuable(i)});
        end
    end
end

if verbose && nSkipped > 0
    fprintf('gapFillFastLP: %d reaction(s) skipped (infeasible LP).\n', nSkipped);
end

% ---- Extract universal reactions that appear in any solution ----
addedMask = candidateSet & isUniversal;
addedRxns = mergedModel.rxns(addedMask);

if isempty(addedRxns)
    if verbose
        fprintf('gapFillFastLP: no universal reactions needed (all gaps already resolved).\n');
    end
    return;
end

% ---- Build new model: draft + selected universal reactions ----
addedModel = removeReactions(mergedModel, ~addedMask, true, true, true);
newModel = mergeModels({model; addedModel}, 'metNames', true);
newModel.id = model.id;
if isfield(model, 'name')
    newModel.name = model.name;
end

if verbose
    fprintf('gapFillFastLP: added %d reaction(s) from universal database.\n', numel(addedRxns));
end
end
