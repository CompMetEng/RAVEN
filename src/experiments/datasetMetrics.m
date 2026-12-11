function metrics = datasetMetrics(fluxData, sims, constrain, varargin)
% datasetMetrics  Agreement between the simulation of one data set and its measurements.
%
% Where datasetRmse condenses the mismatch into one distance, datasetMetrics describes it with
% the numbers that are usually reported for a model prediction: the coefficient of determination
% R2, the mean relative error and the fold error. The growth rates and the exchange fluxes are
% summarised separately, as they have different units and ranges. A condition with weight 0 or
% that could not be solved is left out (an unsolved condition is counted in nInfeasible).
%
% R2 is the coefficient of determination about the line of identity, with the measured values as
% reference: R2 = 1 - sum((measured - simulated).^2) / sum((measured - mean(measured)).^2). It is
% 1 for a perfect prediction, 0 for one that is as good as the mean of the measurements and
% negative for a worse one. It is not the squared Pearson correlation, which ignores a
% systematic offset.
%
% The fold error is how far a prediction is out in proportion, abs(log10(simulated / measured)),
% reported as a factor: 2 is a prediction a factor 2 too high or too low. This suits fluxes that
% span orders of magnitude, where a difference says little. A ratio needs both values to be
% different from zero (more than fluxTolerance) and to have the same sign. Pairs that fail this
% are not dropped but counted in unpredicted, since predicting no flux where there is one, or the
% opposite direction, is a worse error than any finite ratio.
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
%
% Name-Value Arguments
% --------------------
% carbonWeights : containers.Map
%     weights from computeCarbonWeights, to compare the exchange fluxes in Cmmol/gDCW/h. A
%     reaction that is not in the map gets weight 1. Without it the fluxes are compared as they are
%     (mmol/gDCW/h). The growth rates are never weighted (default empty).
% fluxTolerance : double
%     a flux whose absolute value is not larger than this counts as zero (default 1e-9).
%
% Returns
% -------
% metrics : struct
%     structure with the fields growth and fluxes, each with the fields:
%
%     - n : number of measured and simulated pairs.
%     - R2 : coefficient of determination, NaN if n < 2 or the measurements are all equal.
%     - meanRelativeError : mean of abs(simulated - measured) / abs(measured), over the pairs
%       with a measured value other than 0.
%     - medianFoldError : median of the fold error, over the pairs that have a ratio. NaN if none.
%     - meanFoldError : geometric mean of the fold error, over the pairs that have a ratio.
%     - withinTwoFold : fraction of the pairs that have a ratio whose fold error is below 2.
%     - unpredicted : number of pairs without a ratio (zero or opposite sign).
%     - measured, simulated, ids : the pairs, for plotting, with the id of the condition (growth)
%       or of the reaction and condition (fluxes).
%
%     and the field nInfeasible, the number of conditions with weight other than 0 that could
%     not be solved. The fluxes pairs are empty if constrain is false.
%
% Notes
% -----
% datasetMetrics:wrongSimCount is raised if sims and fluxData have different numbers of conditions.
%
% Examples
% --------
% Measured growth rates 0.4, 0.2, 0.1 and 0.3 1/h against simulated 0.4, 0.3, 0.4 and 0.3 1/h
% (R2 is -1 and the median fold error 1.22):
%
%     fluxData.conds = {'a';'b';'c';'d'}; fluxData.grRate = [0.4;0.2;0.1;0.3];
%     sims = repmat(struct('feasible',true,'growth',0), 4, 1);
%     [sims.growth] = deal(0.4, 0.3, 0.4, 0.3);
%     metrics = datasetMetrics(fluxData, sims, false);
%     metrics.growth.R2
%
% See also
% --------
% datasetRmse, simulateConditions, experimentDistance

p = parseRAVENargs(varargin, {'carbonWeights', []; 'fluxTolerance', 1e-9});
carbonWeights = p.carbonWeights;
tol = p.fluxTolerance;
n = numel(fluxData.conds);
if numel(sims) ~= n
    error('datasetMetrics:wrongSimCount', ...
        'sims has %d elements; expected %d to match fluxData.conds.', numel(sims), n);
end
if isfield(fluxData, 'weight') && ~isempty(fluxData.weight)
    active = fluxData.weight(:) ~= 0;
else
    active = true(n, 1);
end

grMeasured = zeros(0, 1);  grSimulated = zeros(0, 1);  grIds = cell(0, 1);
fxMeasured = zeros(0, 1);  fxSimulated = zeros(0, 1);  fxIds = cell(0, 1);
nInfeasible = 0;
for i = 1:n
    if ~active(i)
        continue
    end
    sim = sims(i);
    if ~sim.feasible
        nInfeasible = nInfeasible + 1;
        continue
    end
    if ~isnan(fluxData.grRate(i))
        grMeasured(end+1, 1) = fluxData.grRate(i); %#ok<AGROW>
        grSimulated(end+1, 1) = sim.growth; %#ok<AGROW>
        grIds{end+1, 1} = fluxData.conds{i}; %#ok<AGROW>
    end
    if ~constrain
        continue
    end
    for k = 1:numel(sim.exchRxnIDs)
        col = find(strcmp(fluxData.exchRxnIDs, sim.exchRxnIDs{k}), 1);
        measured = fluxData.exchFluxes(i, col);
        if isnan(measured)
            continue
        end
        w = weightOf(carbonWeights, sim.exchRxnIDs{k});
        fxMeasured(end+1, 1) = w * measured; %#ok<AGROW>
        fxSimulated(end+1, 1) = w * sim.exchFluxes(k); %#ok<AGROW>
        fxIds{end+1, 1} = [sim.exchRxnIDs{k} ' ' fluxData.conds{i}]; %#ok<AGROW>
    end
end
metrics.growth = pairMetrics(grMeasured, grSimulated, grIds, tol);
metrics.fluxes = pairMetrics(fxMeasured, fxSimulated, fxIds, tol);
metrics.nInfeasible = nInfeasible;
end

function s = pairMetrics(measured, simulated, ids, tol)
n = numel(measured);
s = struct('n', n, 'R2', NaN, 'meanRelativeError', NaN, 'medianFoldError', NaN, ...
    'meanFoldError', NaN, 'withinTwoFold', NaN, 'unpredicted', 0, ...
    'measured', measured, 'simulated', simulated, 'ids', {ids});
if n == 0
    return
end
ssTot = sum((measured - mean(measured)).^2);
if n > 1 && ssTot > 0
    s.R2 = 1 - sum((measured - simulated).^2) / ssTot;
end
nonZero = measured ~= 0;
if any(nonZero)
    s.meanRelativeError = mean(abs(simulated(nonZero) - measured(nonZero)) ./ abs(measured(nonZero)));
end
comparable = abs(measured) > tol & abs(simulated) > tol & sign(simulated) == sign(measured);
s.unpredicted = n - sum(comparable);
if any(comparable)
    logRatio = abs(log10(abs(simulated(comparable)) ./ abs(measured(comparable))));
    s.medianFoldError = 10^median(logRatio);
    s.meanFoldError = 10^mean(logRatio);
    s.withinTwoFold = mean(logRatio < log10(2));
end
end

function w = weightOf(carbonWeights, rxnId)
if ~isempty(carbonWeights) && isKey(carbonWeights, rxnId)
    w = carbonWeights(rxnId);
else
    w = 1;
end
end
