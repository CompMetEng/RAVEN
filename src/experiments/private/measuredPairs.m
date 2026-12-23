function pairs = measuredPairs(fluxData, sims, constrain, carbonWeights)
% measuredPairs  The measured and simulated values of one data set that can be compared.
%
% datasetRmse and datasetMetrics score these pairs, so both leave out the same values: conditions
% with weight 0 or without a solution, values that are not measured (NaN) and exchange fluxes of
% -1000 or 1000, which mean unconstrained. A zero-flux reaction gives a pair with the measured
% value 0 if its weighted flux is above the solver tolerance of 1e-9.
%
% Parameters
% ----------
% fluxData : struct
%     the data set that was simulated, as returned by loadFluxData.
% sims : struct
%     result of simulateConditions for that data set, with one element per condition.
% constrain : logical
%     the value given to simulateConditions; false gives the growth rates only.
% carbonWeights : containers.Map
%     weights from computeCarbonWeights, or []. A reaction that is not in the map gets weight 1.
%
% Returns
% -------
% pairs : struct
%     structure with the fields:
%
%     - active : true for the conditions with weight other than 0, one element per condition.
%     - cond : index of the condition of each pair.
%     - kind : 'growth', 'flux' or 'block' (zero-flux reaction) for each pair.
%     - id : condition name (growth) or reaction id for each pair.
%     - measured, simulated : the values as measured and simulated.
%     - weight : carbon weight of each pair; 41 Cmmol/gDCW for a growth rate.

n = numel(fluxData.conds);
if isfield(fluxData, 'weight') && ~isempty(fluxData.weight)
    pairs.active = fluxData.weight(:) ~= 0;
else
    pairs.active = true(n, 1);
end

rows = cell(0, 6);   % cond, kind, id, measured, simulated, weight
for i = find(pairs.active)'
    sim = sims(i);
    if ~sim.feasible
        continue
    end
    if ~isnan(fluxData.grRate(i))
        rows(end+1, :) = {i, 'growth', fluxData.conds{i}, fluxData.grRate(i), sim.growth, 41}; %#ok<AGROW>
    end
    if ~constrain
        continue
    end
    values = fluxData.exchFluxes(i, :);
    isMeasured = ~isnan(values) & abs(values) ~= 1000;
    for k = 1:numel(sim.exchRxnIDs)
        id = sim.exchRxnIDs{k};
        col = find(reshape(strcmp(fluxData.exchRxnIDs, id), 1, []) & isMeasured, 1);
        if ~isempty(col)
            rows(end+1, :) = {i, 'flux', id, values(col), sim.exchFluxes(k), ...
                weightOf(carbonWeights, id)}; %#ok<AGROW>
        end
    end
    for k = 1:numel(sim.blockRxnIDs)
        id = sim.blockRxnIDs{k};
        w = weightOf(carbonWeights, id);
        if abs(w * sim.blockFluxes(k)) > 1e-9
            rows(end+1, :) = {i, 'block', id, 0, sim.blockFluxes(k), w}; %#ok<AGROW>
        end
    end
end
pairs.cond      = reshape([rows{:, 1}], [], 1);
pairs.kind      = rows(:, 2);
pairs.id        = rows(:, 3);
pairs.measured  = reshape([rows{:, 4}], [], 1);
pairs.simulated = reshape([rows{:, 5}], [], 1);
pairs.weight    = reshape([rows{:, 6}], [], 1);
end

function w = weightOf(carbonWeights, rxnId)
if ~isempty(carbonWeights) && isKey(carbonWeights, rxnId)
    w = carbonWeights(rxnId);
else
    w = 1;
end
end
