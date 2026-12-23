function [medium, mediumIdx] = getMinimalMedium(model, varargin)
% getMinimalMedium  Find the minimal set of uptake reactions for growth.
%
% Uses MILP to find the smallest set of exchange reactions that can carry
% uptake flux (lb < 0) while the model achieves a target growth rate. The
% MILP formulation gives a medium with the globally minimal number of
% uptake reactions.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% minGrowth : double
%     minimum objective value (growth rate) the medium must support. If
%     empty, 10 % of the optimum objective value under the current bounds
%     (default empty).
% verbose : logical
%     print the resulting minimal medium (default true).
%
% Returns
% -------
% medium : cell
%     cell array of reaction IDs that form the minimal medium. Empty if
%     no feasible medium can support the requested growth.
% mediumIdx : double
%     column vector of reaction indices corresponding to medium.
%
% Examples
% --------
%     [med, idx] = getMinimalMedium(model)
%     [med, idx] = getMinimalMedium(model, 'minGrowth', 0.05)
%     [med, idx] = getMinimalMedium(model, 'verbose', false)
%
% Notes
% -----
% Only exchange reactions with lb < 0 are candidate uptake reactions.
% Exchange reactions with lb >= 0 are not included.
%
% The MILP formulation:
%   minimise  sum(y_i)
%   s.t.      S v = 0
%             c' v >= minGrowth
%             v_i >= -m_i * y_i   for each candidate uptake reaction i
%             lb_j <= v_j <= ub_j for all reactions j
%             y_i in {0, 1}
%
% The uptake of a nutrient is at most 1000, and m_i is the largest uptake that
% the model allows. A nutrient without which the target cannot be reached has
% y_i = 1 from the start. Both matter for trace nutrients: with an uptake of
% 1e-7 and m_i = 1000, y_i = 1e-10 satisfies the constraint and is an integer
% within the tolerance of the solver. The medium is also checked with an FBA
% in which all other uptake is closed. If the target is not reached, a
% constraint is added that at least one of the closed nutrients is part of
% the medium, and the MILP is solved again. An uptake below about 1e-8 is
% within the feasibility tolerance of the solvers and cannot be told from no
% uptake.
%
% A y_i = 0 forces reaction i to carry non-negative flux (no net uptake);
% y_i = 1 allows it to carry flux as low as -m_i.
%
% The number of uptake reactions is minimal, but the medium is not
% necessarily unique: when several media of the same size support the
% growth rate, the solver returns one of them, and another solver or
% solver version can return a different one.
%
% The MILP is solved with the solver set by setRavenSolver. RAVEN's bundled
% GLPK solves it for small models. The RAVEN:glpkMILP warning issued with
% GLPK states that GLPK works for small problems and that Gurobi is much
% faster and more reliable for larger ones (setRavenSolver('gurobi')).

p = parseRAVENargs(varargin, {'minGrowth',[]; 'verbose',true});
minGrowth = p.minGrowth;
verbose   = p.verbose;

medium    = {};
mediumIdx = zeros(0,1);

% ---- Identify candidate uptake reactions ----
[~, exchIdx] = getExchangeRxns(model);
% Only consider exchange reactions with lb < 0 (able to take up)
lb_cap = max(model.lb(exchIdx), -1000);  % cap at -1000 for numerical safety
isUptake = lb_cap < 0;
uptakeIdx = exchIdx(isUptake);           % indices into model.rxns
uptakeLb  = lb_cap(isUptake);           % effective lower bounds (negative)
model.lb(uptakeIdx) = uptakeLb;
n_uptake  = numel(uptakeIdx);

% ---- Resolve minGrowth ----
sol0 = solveLP(model);
if isempty(minGrowth)
    if sol0.stat ~= 1
        error('RAVEN:infeasible', ...
            'getMinimalMedium: no optimal growth rate under the current bounds. %s.', sol0.msg);
    end
    minGrowth = 0.1 * sol0.f;
end
if minGrowth <= 0
    warning('getMinimalMedium:zeroGrowth', ...
        'minGrowth <= 0; the MILP will accept a zero-growth solution.');
end
isEnough = @(growth) growth >= minGrowth - 1e-6*abs(minGrowth);

if n_uptake == 0
    if verbose
        fprintf('getMinimalMedium: no exchange reactions with lb < 0 found.\n');
    end
    return
end
if isempty(sol0.f) || ~isEnough(sol0.f)
    printNoMedium_(verbose, minGrowth);
    return
end

% ---- Nutrients that every medium needs ----
% Only a nutrient that is taken up in a solution can be one of them
isNeeded = model.ub(uptakeIdx) < 0;
for i = find(sol0.x(uptakeIdx) < 0 & ~isNeeded)'
    isOpen = true(n_uptake,1);
    isOpen(i) = false;
    isNeeded(i) = ~isEnough(growthOn_(model, uptakeIdx(~isOpen)));
end

% ---- Largest possible uptake of the other nutrients ----
% As coefficient of the indicator it keeps the uptake of a trace nutrient
% comparable to the coefficient
maxUptake = -uptakeLb;
testModel = model;
hsSol = [];
for i = find(~isNeeded)'
    testModel.c(:) = 0;
    testModel.c(uptakeIdx(i)) = -1;
    [sol, hsSol] = solveLP(testModel, 0, [], hsSol);
    if ~isempty(sol.f)
        maxUptake(i) = min(maxUptake(i), 1.01*sol.f);
    end
end
canTakeUp = isNeeded | maxUptake > 1e-9;
maxUptake(~canTakeUp) = 1;

% ---- Build MILP ----
n_mets = numel(model.mets);
n_rxns = numel(model.rxns);
n_vars = n_rxns + n_uptake;   % [flux vars | binary uptake indicators]

% Objective: minimise sum(y)
obj = [zeros(n_rxns,1); ones(n_uptake,1)];

% 1. Steady-state: S*v = 0   (n_mets rows)
A_ss = [model.S, sparse(n_mets, n_uptake)];
b_ss = zeros(n_mets, 1);

% 2. Growth lower bound: c'*v >= minGrowth   (1 row)
A_grw = [model.c', sparse(1, n_uptake)];
b_grw = minGrowth;

% 3. Uptake coupling: v_i + maxUptake_i*y_k >= 0   (n_uptake rows)
%    coefficient of v_i (in flux block) = 1
%    coefficient of y_k (in binary block, k-th uptake var) = maxUptake_i (> 0)
rows  = (1:n_uptake)';
colsV = uptakeIdx;
colsY = n_rxns + (1:n_uptake)';
A_upt = sparse([rows; rows], [colsV; colsY], [ones(n_uptake,1); maxUptake], n_uptake, n_vars);
b_upt = zeros(n_uptake, 1);

% Assemble — prob.a is the "original" A (without solver slack columns) and
% is used by optimizeProb to know how many variables to return in res.full.
prob.A       = [A_ss; A_grw; A_upt];
prob.a       = prob.A;
prob.b       = [b_ss; b_grw; b_upt];
prob.csense  = [repmat('E',1,n_mets), 'G', repmat('G',1,n_uptake)];
prob.c       = obj;
prob.osense  = 1;   % minimise
prob.lb      = [model.lb; double(isNeeded)];
prob.ub      = [model.ub; double(canTakeUp)];
prob.vartype = [repmat('C', 1, n_rxns), repmat('I', 1, n_uptake)];

% ---- Solve ----
while true
    sol = optimizeProb(prob, [], false);
    if ~checkSolution(sol)
        printNoMedium_(verbose, minGrowth);
        return
    end
    inMedium = sol.full(n_rxns + 1 : end) > 0.5;
    if isEnough(growthOn_(model, uptakeIdx(~inMedium)))
        break
    end
    % Open nutrients as long as the target is not reached. The medium needs at
    % least one of those that are then still closed
    isClosed = ~inMedium;
    for i = find(isClosed)'
        isClosed(i) = false;
        if isEnough(growthOn_(model, uptakeIdx(isClosed)))
            isClosed(i) = true;
        end
    end
    prob.A(end+1, n_rxns + find(isClosed)) = 1;
    prob.a = prob.A;
    prob.b(end+1) = 1;
    prob.csense(end+1) = 'G';
end

% ---- Extract result ----
mediumIdx = uptakeIdx(inMedium);
medium    = model.rxns(mediumIdx);

if verbose
    printMedium_(model, medium, mediumIdx, minGrowth, n_uptake);
end
end

%--------------------------------------------------------------------------
function growth = growthOn_(model, closedRxns)
% Maximal growth without uptake by closedRxns
    model.lb(closedRxns) = 0;
    sol = solveLP(model);
    growth = sol.f;
    if isempty(growth)
        growth = -Inf;
    end
end

function printNoMedium_(verbose, minGrowth)
    if verbose
        fprintf('getMinimalMedium: no feasible solution.\n');
        fprintf('  The model may not be able to grow at minGrowth=%.4g with any medium.\n', minGrowth);
    end
end

function printMedium_(model, medium, mediumIdx, minGrowth, nCandidates)
    W = 62;
    fprintf('\n%s\n', repmat('=', 1, W));
    fprintf('  Minimal medium  (%d of %d candidate uptake reactions)\n', ...
        numel(medium), nCandidates);
    fprintf('  Target growth: %.4g\n', minGrowth);
    fprintf('%s\n', repmat('-', 1, W));
    if isempty(medium)
        fprintf('  (none — model can grow without any uptake)\n');
    else
        for i = 1:numel(medium)
            ri  = mediumIdx(i);
            nm  = '';
            if isfield(model,'rxnNames') && ri <= numel(model.rxnNames)
                nm = char(model.rxnNames{ri});
            end
            if numel(nm) > 35, nm = [nm(1:32) '...']; end
            fprintf('  %-20s  %s\n', medium{i}, nm);
        end
    end
    fprintf('%s\n\n', repmat('=', 1, W));
end
