classdef tSolver < RavenTestCase
% tSolver  Tests for the LP/QP solving and solver-configuration functions in solver/.

    methods (Test)

        function setRavenSolverAcceptsGlpk(testCase)
            testCase.verifyWarningFree(@() setRavenSolver('glpk'));
        end

        function setRavenSolverGlpkProvidesInterface(testCase)
            setRavenSolver('glpk');
            testCase.verifyTrue(isfile(fullfile(findRAVENroot(),'src','external','GLPKmex',['glpkcc.' mexext])) || ~isempty(which('glpkcc')));
        end

        function setRavenSolverSessionOnlyKeepsStoredChoice(testCase)
            had = ispref('RAVEN','solver');
            if had; old = getpref('RAVEN','solver'); end
            testCase.addTeardown(@() restorePref(had, ternary(had, old)));
            setpref('RAVEN','solver','highs');
            global RAVENSOLVER %#ok<TLEV>
            setRavenSolver('glpk','persist',false);
            testCase.verifyEqual(getpref('RAVEN','solver'), 'highs');
            testCase.verifyEqual(RAVENSOLVER, 'glpk');
            setRavenSolver('glpk');
            testCase.verifyEqual(getpref('RAVEN','solver'), 'glpk');
        end

        function setRavenSolverRejectsUnknownOption(testCase)
            testCase.verifyError(@() setRavenSolver('glpk','other',true), 'RAVEN:setRavenSolver:input');
        end

        function optimizeProbReportsStoredSolverWithoutInterface(testCase)
            had = ispref('RAVEN','solver');
            if had; old = getpref('RAVEN','solver'); end
            testCase.addTeardown(@() restorePref(had, ternary(had, old)));
            global RAVENSOLVER %#ok<TLEV>
            RAVENSOLVER = '';
            setpref('RAVEN','solver','gurobi');
            if ~isempty(which('gurobi'))
                testCase.assumeFail('Gurobi is installed');
            end
            prob.c = 1; prob.A = sparse(1,1); prob.b_L = 0; prob.b_U = 1; prob.lb = 0; prob.ub = 1;
            prob.osense = -1; prob.csense = 'E'; prob.vartype = 'C';
            testCase.verifyError(@() optimizeProb(prob), 'RAVEN:badInput');
            RAVENSOLVER = '';
        end

        function setRavenSolverRejectsUnknown(testCase)
            testCase.verifyError(@() setRavenSolver('notarealsolver'), ?MException);
        end

        function solveLPFindsOptimum(testCase)
            sol = solveLP(testCase.model);
            testCase.verifyEqual(sol.stat, 1);
            testCase.verifyNumElements(sol.x, numel(testCase.model.rxns));
            testCase.verifyEqual(sol.f, 0.87392, 'AbsTol', 1e-3);
        end

        function solveLPMinimiseFluxes(testCase)
            sol = solveLP(testCase.model, 1);
            testCase.verifyEqual(sol.stat, 1);
        end

        function optimizeProbSolvesLP(testCase)
            res = optimizeProb(testCase.modelLP());
            testCase.verifyClass(res, 'struct');
            testCase.verifyTrue(isfield(res, 'obj'));
        end

        function optimizeProbReportsTimeLimit(testCase)
            res = optimizeProb(testCase.modelLP());
            testCase.verifyTrue(isfield(res, 'hitTimeLimit'));
            testCase.verifyTrue(islogical(res.hitTimeLimit));
            %The problem is solved long before the time limit is reached
            testCase.verifyFalse(res.hitTimeLimit);
        end

        function optimizeProbSolvesMILPWithGlpk(testCase)
            % A binary knapsack whose LP relaxation (9.33) differs from the
            % integer optimum (8, items 1 and 3). GLPK solves it, with a
            % warning that recommends Gurobi.
            evalc('setRavenSolver(''glpk'')');
            prob = struct();
            prob.c       = [-5; -4; -3];
            prob.A       = sparse([2 3 1]);
            prob.a       = prob.A;
            prob.b       = 4;
            prob.csense  = 'L';
            prob.lb      = zeros(3,1);
            prob.ub      = ones(3,1);
            prob.osense  = 1;
            prob.vartype = 'BBB';
            res = testCase.verifyWarning(@() optimizeProb(prob,[],false), 'RAVEN:glpkMILP');
            testCase.verifyEqual(res.stat, 1);
            testCase.verifyEqual(res.obj, -8, 'AbsTol', 1e-9);
            testCase.verifyEqual(res.full, [1; 0; 1], 'AbsTol', 1e-9);
            testCase.verifyEqual(res.mipgap, 0);
        end

        function optimizeProbSolvesMILPWithHighs(testCase)
            % The binary knapsack of the GLPK test, solved through the
            % HiGHS MEX interface when it is on the path
            testCase.assumeTrue(~isempty(which('highsmex')));
            testCase.addTeardown(@() evalc('setRavenSolver(''glpk'')'));
            evalc('setRavenSolver(''highs'')');
            res = optimizeProb(testCase.knapsack(), [], false);
            testCase.verifyEqual(res.stat, 1);
            testCase.verifyEqual(res.obj, -8, 'AbsTol', 1e-9);
            testCase.verifyEqual(res.full, [1; 0; 1], 'AbsTol', 1e-9);
            testCase.verifyEqual(res.mipgap, 0);
            testCase.verifyFalse(res.hitTimeLimit);
        end

        function optimizeProbSolvesMILPWithScip(testCase)
            % The binary knapsack of the GLPK test, solved through the SCIP MEX
            % interface when it is on the path
            testCase.assumeTrue(~isempty(which('scip')));
            testCase.addTeardown(@() evalc('setRavenSolver(''glpk'')'));
            evalc('setRavenSolver(''scip'')');
            res = optimizeProb(testCase.knapsack(), [], false);
            testCase.verifyEqual(res.stat, 1);
            testCase.verifyEqual(res.obj, -8, 'AbsTol', 1e-6);
            testCase.verifyEqual(res.full, [1; 0; 1], 'AbsTol', 1e-6);
        end

        function optimizeProbHighsReportsTimeLimit(testCase)
            testCase.assumeTrue(~isempty(which('highsmex')));
            testCase.addTeardown(@() evalc('setRavenSolver(''glpk'')'));
            evalc('setRavenSolver(''highs'')');
            % a time limit that is over before the solve starts
            res = optimizeProb(testCase.knapsack(), struct('time_limit', 1e-9), false);
            testCase.verifyTrue(res.hitTimeLimit);
            testCase.verifyEqual(res.stat, 0);
        end

        function optimizeProbHighsMatchesGlpkOnLP(testCase)
            % The objective, the fluxes and the duals of an LP agree with GLPK
            testCase.assumeTrue(~isempty(which('highsmex')));
            testCase.addTeardown(@() evalc('setRavenSolver(''glpk'')'));
            prob = testCase.modelLP();
            evalc('setRavenSolver(''glpk'')');
            resGlpk = optimizeProb(prob);
            evalc('setRavenSolver(''highs'')');
            resHighs = optimizeProb(prob);
            testCase.verifyEqual(resHighs.stat, resGlpk.stat);
            testCase.verifyEqual(resHighs.obj, resGlpk.obj, 'AbsTol', 1e-6, 'RelTol', 1e-6);
            testCase.verifyEqual(size(resHighs.full), size(resGlpk.full));
            testCase.verifyEqual(size(resHighs.dual), size(resGlpk.dual));
            testCase.verifyEqual(size(resHighs.rcost), size(resGlpk.rcost));
            % the duals of a degenerate LP are not unique, so the check is the
            % relation that every dual pair satisfies, with the signs of GLPK
            testCase.verifyEqual(resGlpk.rcost, -prob.c - prob.A' * resGlpk.dual, 'AbsTol', 1e-6);
            testCase.verifyEqual(resHighs.rcost, -prob.c - prob.A' * resHighs.dual, 'AbsTol', 1e-6);
        end

        function optimizeProbSolvesMILPWithCobraGlpk(testCase)
            % The same knapsack through the COBRA Toolbox's GLPK interface.
            testCase.assumeDependency(~isempty(which('changeCobraSolver')), 'COBRA Toolbox');
            global CBT_MILP_SOLVER %#ok<GVMIS>
            origMILP = CBT_MILP_SOLVER;
            evalc('changeCobraSolver(''glpk'',''MILP'',0);');
            evalc('setRavenSolver(''cobra'')');
            testCase.addTeardown(@() evalc('setRavenSolver(''glpk'')'));
            if ~isempty(origMILP)
                testCase.addTeardown(@() changeCobraSolver(origMILP,'MILP',0));
            end
            prob = struct();
            prob.c       = [-5; -4; -3];
            prob.A       = sparse([2 3 1]);
            prob.a       = prob.A;
            prob.b       = 4;
            prob.csense  = 'L';
            prob.lb      = zeros(3,1);
            prob.ub      = ones(3,1);
            prob.osense  = 1;
            prob.vartype = 'BBB';
            res = testCase.verifyWarning(@() optimizeProb(prob,[],false), 'RAVEN:glpkMILP');
            testCase.verifyEqual(res.stat, 1);
            testCase.verifyEqual(res.obj, -8, 'AbsTol', 1e-6);
            testCase.verifyEqual(res.full, [1; 0; 1], 'AbsTol', 1e-6);
        end

        function getMinimalMediumRunsOnGlpk(testCase)
            evalc('setRavenSolver(''glpk'')');
            warnState = warning('off','RAVEN:glpkMILP');
            testCase.addTeardown(@() warning(warnState));
            [medium, idx] = getMinimalMedium(testCase.model, 'verbose', false);
            testCase.verifyNotEmpty(medium);
            m = testCase.model;
            inMedium = false(numel(m.rxns),1); inMedium(idx) = true;
            [~, exchIdx] = getExchangeRxns(m);
            m.lb(intersect(exchIdx, find(~inMedium & m.lb < 0))) = 0;
            sol = solveLP(m);
            testCase.verifyGreaterThan(sol.f, 0);
        end

        function checkSolutionOnFeasibleProblem(testCase)
            res = optimizeProb(testCase.modelLP());
            [isFeasible, isOptimal] = checkSolution(res);
            testCase.verifyTrue(logical(isFeasible));
            testCase.verifyTrue(logical(isOptimal));
        end

        function splitProbForConditioningReturnsProb(testCase)
            [p2, condInfo] = splitProbForConditioning(testCase.modelLP(), 1e6); %#ok<ASGLU>
            testCase.verifyClass(p2, 'struct');
        end

    end

    methods (Access = private)
        function prob = knapsack(~)
            % A binary knapsack whose LP relaxation (9.33) differs from the
            % integer optimum (8, items 1 and 3)
            prob = struct();
            prob.c       = [-5; -4; -3];
            prob.A       = sparse([2 3 1]);
            prob.a       = prob.A;
            prob.b       = 4;
            prob.csense  = 'L';
            prob.lb      = zeros(3,1);
            prob.ub      = ones(3,1);
            prob.osense  = 1;
            prob.vartype = 'BBB';
        end

        function prob = modelLP(testCase)
            % Build the COBRA-style LP problem for the test model exactly as
            % solveLP does, so the low-level solver functions get a valid input.
            m = testCase.model;
            nMets = size(m.S, 1);
            prob = [];
            prob.c = [m.c * -1; zeros(nMets, 1)];
            prob.b = zeros(nMets, 1);
            prob.lb = [m.lb; m.b(:, 1)];
            prob.ub = [m.ub; m.b(:, min(size(m.b, 2), 2))];
            prob.csense = repmat('E', 1, numel(prob.b));
            prob.osense = 1;
            prob.vartype = repmat('C', 1, numel(prob.c));
            prob.A = [m.S, -speye(nMets)];
            prob.a = m.S;
        end
    end
end

function v = ternary(cond, a)
if cond; v = a; else; v = []; end
end

function restorePref(had, old)
global RAVENSOLVER %#ok<TLEV>
RAVENSOLVER = '';
if had
    setpref('RAVEN','solver',old);
elseif ispref('RAVEN','solver')
    rmpref('RAVEN','solver');
end
end
