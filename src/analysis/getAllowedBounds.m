function [minFluxes, maxFluxes, exitFlags, nSolved]=getAllowedBounds(model,varargin)
% getAllowedBounds  Return the minimal and maximal fluxes through reactions.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% rxns : cell or logical or double
%     either a cell array of reaction IDs, a logical vector with the same
%     number of elements as reactions in the model, or a vector of
%     reaction indexes (default model.rxns). An empty cell array or mask
%     selects none.
% runParallel : logical
%     run the calculations in parallel (default true). Parallel processing
%     requires the MATLAB Parallel Computing Toolbox; without it, the
%     calculations run serially regardless of this setting. For a few
%     reactions, the overhead of parallel processing exceeds the time it
%     saves.
%
% verifyEnds : logical
%     skip the linear program of an end of a reaction when a solution that
%     was already calculated has that reaction at its model bound (the lower
%     bound for the minimum, the upper bound for the maximum, within 1e-9 in
%     absolute terms): the end is then the bound itself. Every solution of
%     the analysis is inspected, in the order of the reactions, and each
%     worker of a parallel run inspects its own. This saves a large share of
%     the linear programs of genome-scale models (default false).
%
% Returns
% -------
% minFluxes : double
%     minimal allowed fluxes.
% maxFluxes : double
%     maximal allowed fluxes.
% exitFlags : double
%     a matrix with one row per reaction. Column 1 holds the solver status
%     of the minimisation and column 2 the status of the maximisation
%     (1 if a flux could be calculated).
% nSolved : double
%     the number of linear programs that were solved.
%
% Notes
% -----
% In cases where no solution can be calculated, NaN is returned. A flux without
% limit (only possible with infinite bounds) is returned as Inf or -Inf, with
% exit flag 0.
%
% Examples
% --------
%     [minFluxes, maxFluxes, exitFlags] = getAllowedBounds(model, rxns, runParallel);

p=parseRAVENargs(varargin, {'rxns',[]; 'runParallel',true; 'verifyEnds',false});
rxns=p.rxns;
runParallel=p.runParallel;
if isequal(rxns,[])
    rxns = 1:numel(model.rxns);
elseif ~islogical(rxns) && ~isnumeric(rxns)
    rxns = convertCharArray(rxns);
    rxns = getIndexes(model,rxns, 'rxns');
elseif islogical(rxns)
    rxns = find(rxns);
end
rxns = rxns(:);

nW = parallelWorkersRAVEN(runParallel);

minFluxes = zeros(numel(rxns),1);
maxFluxes = zeros(numel(rxns),1);
exitFlags = zeros(numel(rxns),2);
c = zeros(numel(model.rxns),1);

if p.verifyEnds
    k = numel(rxns);
    nChunk = 1;
    if nW > 0 && k > 0
        pool = gcp;
        nChunk = max(1, min(k, pool.NumWorkers));
    end
    pos = cell(nChunk, 1);
    for ch = 1:nChunk
        pos{ch} = ch:nChunk:k;
    end
    parts = cell(nChunk, 1);
    model.c = c;
    parfor (ch = 1:nChunk, nW)
        parts{ch} = rangesChunk(model, rxns(pos{ch}));
    end
    nSolved = 0;
    for ch = 1:nChunk
        minFluxes(pos{ch}) = parts{ch}.mn;
        maxFluxes(pos{ch}) = parts{ch}.mx;
        exitFlags(pos{ch}, :) = parts{ch}.flags;
        nSolved = nSolved + parts{ch}.nSolved;
    end
    return
end
nSolved = 2*numel(rxns);

PB = progressReport(numel(rxns),'Running getAllowedBounds');
parfor (i = 1:numel(rxns), nW)
    count(PB)
    tmpModel = model;
    tmpModel.c = c;

    % Get maximal flux
    tmpModel.c(rxns(i)) = 1;
    [solMax,hsSol]=solveLP(tmpModel);
    if isequal(solMax.f,Inf)
        maxFluxes(i) = Inf;
    elseif ~isempty(solMax.f)
        maxFluxes(i) = solMax.x(rxns(i));
    else
        maxFluxes(i) = NaN;
    end

    % Get minimal flux
    tmpModel.c(rxns(i)) = -1;
    solMin = solveLP(tmpModel,[],[],hsSol);
    if isequal(solMin.f,Inf)
        minFluxes(i) = -Inf;
    elseif ~isempty(solMin.f)
        minFluxes(i) = solMin.x(rxns(i));
    else
        minFluxes(i) = NaN;
    end
    exitFlags(i,:) = [solMin.stat solMax.stat];

end
end

function out = rangesChunk(model, idx)
% Minimum and maximum of the reactions idx, one linear program per end that is
% not known yet. An end is known when a solution has the reaction at its model
% bound within tol (the solver feasibility tolerance is 1e-9): the end is then
% the model bound, not the value of the solution.
tol = 1e-9;
k = numel(idx);
lb = model.lb(idx);
ub = model.ub(idx);
okMin = false(k, 1);
okMax = false(k, 1);
mn = NaN(k, 1);
mx = NaN(k, 1);
flags = zeros(k, 2);
nSolved = 0;
for a = 1:k
    hs = [];            % the minimum continues from the basis of the maximum of the same reaction only
    for e = [2 1]       % maximum first, then minimum, as getAllowedBounds
        if (e == 2 && okMax(a)) || (e == 1 && okMin(a))
            if e == 2
                mx(a) = ub(a);
            else
                mn(a) = lb(a);
            end
            flags(a, e) = 1;
            continue
        end
        model.c(idx(a)) = 2*e - 3;      % -1 for the minimum, 1 for the maximum
        [sol, hsNew] = solveLP(model, [], [], hs);
        model.c(idx(a)) = 0;
        nSolved = nSolved + 1;
        flags(a, e) = sol.stat;
        if isempty(sol.f) || isempty(sol.x)
            continue            % NaN, as without verifyEnds
        end
        hs = hsNew;
        x = sol.x(idx);
        if isinf(sol.f)     % unbounded; x is some feasible flux distribution
            value = (2*e - 3)*Inf;
        else
            value = x(a);
        end
        if e == 2
            mx(a) = value;
        else
            mn(a) = value;
        end
        if all(isfinite(x))
            okMax = okMax | (isfinite(ub) & x >= ub - tol);
            okMin = okMin | (isfinite(lb) & x <= lb + tol);
        end
    end
end
out = struct('mn', mn, 'mx', mx, 'flags', flags, 'nSolved', nSolved);
end
