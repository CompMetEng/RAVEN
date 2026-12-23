function [rmse, rmseList] = datasetRmse(fluxData, sims, constrain, carbonWeights, varargin)
% datasetRmse  Distance between the simulation of one data set and its measurements.
%
% The error of a flux condition (constrain true) is the root mean square of the differences
% between carbon-weighted simulated and measured values: the growth rate, every measured exchange
% flux and every zero-flux reaction (measured as 0). Left out are values that are not measured
% (NaN), fluxes of -1000 or 1000 (unconstrained, see loadFluxData) and zero-flux reactions with a
% weighted flux of at most 1e-9, so that correct predictions do not dilute the error. The error of
% a maximum-growth condition (constrain false) is the absolute difference of the carbon-weighted
% growth rates. A condition that could not be solved gets the penalty. The distance is the mean of
% the condition errors, each multiplied by the condition weight if the data has weights (the mean
% is over the conditions, not divided by the sum of the weights). A condition with weight 0 or
% without any measured value has error NaN and is not part of the mean. Values are in Cmmol/gDCW/h
% (see computeCarbonWeights).
%
% Parameters
% ----------
% fluxData : struct
%     the data set that was simulated, as returned by loadFluxData.
% sims : struct
%     result of simulateConditions for that data set.
% constrain : logical
%     the value given to simulateConditions: true compares growth and exchange fluxes, false
%     growth only.
% carbonWeights : containers.Map
%     weights from computeCarbonWeights. A reaction that is not in the map gets weight 1.
%
% Name-Value Arguments
% --------------------
% penalty : double
%     error of a condition that could not be solved (default 99), large enough that a model that
%     cannot grow scores worse than one that grows with a large error.
%
% Returns
% -------
% rmse : double
%     weighted mean of the errors of the conditions with weight other than 0 (Cmmol/gDCW/h). NaN
%     if no condition has an error.
% rmseList : double
%     error of each condition before weighting, with the penalty for unsolved conditions; NaN for
%     weight 0 or without measured values.
%
% Notes
% -----
% datasetRmse:wrongSimCount is raised if sims and fluxData have different numbers of conditions.
%
% Examples
% --------
% One maximum-growth condition with measured growth 0.4 1/h and simulated growth 0.5 1/h; the
% error is 0.1 * 41:
%
%     fluxData.conds = {'glc'}; fluxData.grRate = 0.4;
%     sims = struct('feasible', true, 'growth', 0.5);
%     [rmse, rmseList] = datasetRmse(fluxData, sims, false, containers.Map())   % 4.1
%
% See also
% --------
% simulateConditions, computeCarbonWeights, experimentDistance, datasetMetrics

p = parseRAVENargs(varargin, {'penalty', 99});
penalty = p.penalty;

n = numel(fluxData.conds);
if numel(sims) ~= n
    error('datasetRmse:wrongSimCount', ...
        'sims has %d elements; expected %d to match fluxData.conds.', numel(sims), n);
end

pairs = measuredPairs(fluxData, sims, constrain, carbonWeights);
squared = (pairs.weight .* pairs.measured - pairs.weight .* pairs.simulated).^2;
rmseList = NaN(n, 1);
for i = find(pairs.active)'
    if ~sims(i).feasible
        rmseList(i) = penalty;
    elseif any(pairs.cond == i)
        rmseList(i) = sqrt(mean(squared(pairs.cond == i)));
    end
end

weighted = rmseList;
if isfield(fluxData, 'weight') && ~isempty(fluxData.weight)
    weighted = rmseList .* fluxData.weight(:);
end
rmse = mean(weighted(~isnan(rmseList)));
end
