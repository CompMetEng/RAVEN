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


        function solveLPMinimiseFluxesWithBackwardsReaction(testCase)
            % Uptake reactions with lb<0 and rev=0. The smallest sum of
            % fluxes is 30: BIO 10 and both uptakes 10, without RESP.
            m = solverToy({'EX_s','EX_o','BIO','RESP'}, {'S','O'}, ...
                [-1 0 -1 -1; 0 -1 -1 -6], [-1000 -1000 0 0], [0 0 10 1000], [0 0 1 0]);
            m.rev(:) = 0;
            sol = solveLP(m, 1);
            testCase.verifyEqual(sol.x, [-10; -10; 10; 0], 'AbsTol', 1e-3);
        end

        function solveLPKeepsSignOfObjectiveAfterFailedHotStart(testCase)
            % A stand-in for Gurobi fails when it is given a basis and
            % returns the optimum of the toy model otherwise.
            global RAVENSOLVER %#ok<TLEV>
            testCase.addTeardown(@() restoreSolver(RAVENSOLVER));
            d = tempname; mkdir(d);
            writeLines(fullfile(d,'gurobi.m'), {'function r = gurobi(p,~)', ...
                'if isfield(p,''vbasis'')', '    r = struct(''status'',''NUMERIC'');', '    return', 'end', ...
                'r = struct(''status'',''OPTIMAL'',''x'',[10;10;0],''objval'',-10,''vbasis'',zeros(3,1),''cbasis'',0);', 'end'});
            addpath(d); clear gurobi
            testCase.addTeardown(@() removeStandIn(d,'gurobi'));
            setRavenSolver('gurobi','persist',false);
            m = solverToy({'IN','OUT'}, {'A'}, [1 -1], [0 0], [10 1000], [0 1]);
            [~, hsSol] = solveLP(m);
            sol = solveLP(m, 0, [], hsSol);
            testCase.verifyEqual(sol.stat, 1);
            testCase.verifyEqual(sol.f, 10);
        end

        function solveLPTellsUnboundedFromInfeasible(testCase)
            global RAVENSOLVER %#ok<TLEV>
            testCase.addTeardown(@() restoreSolver(RAVENSOLVER));
            solvers = {'gurobi','highs'};
            solvers = solvers(~cellfun(@(s) isempty(which(s)), {'gurobi','callhighs'}));
            testCase.assumeNotEmpty(solvers);
            m = solverToy({'IN','BIO'}, {'A'}, [1 -1], [0 1], [Inf Inf], [0 1]);
            m2 = m; m2.ub(1) = 0;
            for i = 1:numel(solvers)
                setRavenSolver(solvers{i},'persist',false);
                for minFlux = [0 1]
                    sol = solveLP(m, minFlux);
                    testCase.verifyEqual(sol.stat, 0, solvers{i});
                    testCase.verifyEqual(sol.f, Inf, solvers{i});
                    testCase.verifySubstring(sol.msg, 'unbounded');
                    testCase.verifyEqual(full(m.S*sol.x), 0, 'AbsTol', 1e-6);
                    testCase.verifyGreaterThanOrEqual(sol.x(2), 1-1e-6);
                end
                sol = solveLP(m2);
                testCase.verifyEqual(sol.stat, -1, solvers{i});
                testCase.verifySubstring(sol.msg, 'infeasible');
            end
        end

        function solveLPReturnsPositiveZero(testCase)
            m = solverToy({'IN','BIO'}, {'A'}, [1 -1], [0 0], [0 1000], [0 1]);
            for minFlux = [0 1]
                sol = solveLP(m, minFlux);
                testCase.verifyEqual(sol.stat, 1);
                testCase.verifyEqual(sprintf('%.4f', sol.f), '0.0000');
            end
        end

        function solveLPMinimalNumberOfFluxesCanBeZero(testCase)
            testCase.assumeMILPSolver();
            m = solverToy({'IN','BIO'}, {'A'}, [1 -1], [0 0], [0 1000], [0 1]);
            sol = testCase.verifyWarningFree(@() solveLP(m, 3));
            testCase.verifyEqual(sol.stat, 1);
            testCase.verifyEqual(sol.x, [0; 0], 'AbsTol', 1e-9);
        end

        function solveLPMinimalNumberOfFluxesIsBalanced(testCase)
            % A backwards reaction with rev=0, and a model with ids that
            % end with _REV.
            testCase.assumeMILPSolver();
            m = solverToy({'EX_s','BIO'}, {'S'}, [-1 -1], [-1000 0], [0 10], [0 1]);
            sol = solveLP(m, 3);
            testCase.verifyEqual(sol.x, [-10; 10], 'AbsTol', 1e-4);
            m = solverToy({'UP','R1','R1_REV','BIO'}, {'S','P'}, [0 -1 1 -1; 1 1 -1 0], ...
                [0 0 0 5], [10 1000 1000 10], [0 0 0 1]);
            sol = solveLP(m, 3);
            testCase.verifyEqual(sol.x, [10; 0; 10; 10], 'AbsTol', 1e-4);
        end

        function optimizeProbTranslatesOptionsForScip(testCase)
            % A stand-in for the SCIP interface returns its options.
            global RAVENSOLVER %#ok<TLEV>
            testCase.addTeardown(@() restoreSolver(RAVENSOLVER));
            d = tempname; mkdir(d);
            writeLines(fullfile(d,'scip.m'), {'function [x,f,s,st] = scip(varargin)', ...
                'if nargin>0; setappdata(0,''scipOptions'',varargin{13}); end', ...
                'x = [1;0;1]; f = -8; s = 23; st = struct(''PrimalBound'',-8,''DualBound'',-9);', 'end'});
            addpath(d); clear scip
            testCase.addTeardown(@() removeStandIn(d,'scip'));
            setRavenSolver('scip','persist',false);
            params = struct('TimeLimit',7,'MIPGap',0.1,'MIPGapAbs',0.4,'seed',3,'intTol',1e-9);
            res = optimizeProb(testCase.knapsack(), params, false);
            given = getappdata(0,'scipOptions'); rmappdata(0,'scipOptions');
            options = given.solverOpts;
            for wanted = {'limits/time',7; 'limits/gap',0.1; 'limits/absgap',0.4; 'randomization/randomseedshift',3}'
                row = find(strcmp(options(:,1),wanted{1}),1,'last');
                testCase.verifyEqual(options{row,2}, wanted{2}, wanted{1});
            end
            % 23 is the time limit of SCIP 10
            testCase.verifyTrue(res.hitTimeLimit);
            testCase.verifyEqual(res.stat, 2);
            testCase.verifyEqual(res.mipgap, 1/8, 'AbsTol', 1e-12);
        end

        function optimizeProbFindsGlpkOutsideTheRavenFolder(testCase)
            testCase.assumeFalse(isfolder(fullfile(testCase.ravenRoot,'src','external','GLPKmex')));
            global RAVENSOLVER %#ok<TLEV>
            testCase.addTeardown(@() restoreSolver(RAVENSOLVER));
            d = tempname; folder = fullfile(d,'GLPKmex'); mkdir(folder);
            writeLines(fullfile(folder,['glpkcc.' mexext]), {''});
            writeLines(fullfile(folder,'glpk.m'), {'function [x,f,s,e] = glpk(varargin)', ...
                'x = [10;10;0]; f = -10; s = 5; e = struct(''lambda'',0,''redcosts'',zeros(3,1));', 'end'});
            old = getpref('RAVEN','binaryDir','');
            setpref('RAVEN','binaryDir',d);
            testCase.addTeardown(@() setpref('RAVEN','binaryDir',old));
            clear optimizeProb glpk
            testCase.addTeardown(@() clear('optimizeProb'));
            addpath(folder);
            testCase.addTeardown(@() removeStandIn(folder,'glpk'));
            setRavenSolver('glpk','persist',false);
            before = pwd;
            m = solverToy({'IN','OUT'}, {'A'}, [1 -1], [0 0], [10 1000], [0 1]);
            sol = solveLP(m);
            testCase.verifyEqual(sol.f, 10);
            testCase.verifyEqual(pwd, before);
        end

        function sessionSolverIsUsedByParallelWorkers(testCase)
            testCase.assumeDependency(~isempty(ver('parallel')), 'Parallel Computing Toolbox');
            testCase.assumeDependency(~isempty(which('gurobi')) && ~isempty(which('callhighs')), 'two solvers');
            global RAVENSOLVER %#ok<TLEV>
            testCase.addTeardown(@() restoreSolver(RAVENSOLVER));
            if strcmp(getpref('RAVEN','solver','highs'),'gurobi')
                choice = 'highs';
            else
                choice = 'gurobi';
            end
            delete(gcp('nocreate'));
            evalc('pool = parpool(1);');
            testCase.addTeardown(@() delete(gcp('nocreate')));
            setRavenSolver(choice,'persist',false);
            m = solverToy({'IN','OUT'}, {'A'}, [1 -1], [0 0], [10 10], [0 0]);
            evalc('getAllowedBounds(m);');
            f = parfeval(pool, @evalc, 1, 'global RAVENSOLVER; disp(RAVENSOLVER)');
            testCase.verifyEqual(strtrim(fetchOutputs(f)), choice);
        end

        function optimizeProbKeepsSmallBoundsWithGlpk(testCase)
            % A lower bound of 1e-4 forces a flux, and is infeasible when the
            % reactions that would balance it are closed.
            testCase.assumeSolver('glpk');
            prob = struct('A',sparse([1 0 1 -1;0 -1 -1 1]),'b',[0;0],'c',[0;1;1;1], ...
                'lb',[1e-4;0;0;0],'ub',[10;1000;0;1000],'csense','EE','osense',1,'vartype','CCCC');
            prob.a = prob.A;
            res = optimizeProb(prob, [], false);
            testCase.verifyEqual(res.full, [1e-4;1e-4;0;1e-4], 'AbsTol', 1e-9);
            prob.lb(1) = 1e-5; prob.ub(4) = 0;
            testCase.verifyFalse(checkSolution(optimizeProb(prob, [], false)));
        end

        function getRavenSolverPrefersGurobiAndStoresNothing(testCase)
            % Nothing is stored and nothing is selected in this session. A stand-in for
            % gurobi decides whether Gurobi works.
            testCase.assumeDependency(~isempty(which('callhighs')), 'HiGHS');
            had = ispref('RAVEN','solver');
            if had; old = getpref('RAVEN','solver'); rmpref('RAVEN','solver'); end
            testCase.addTeardown(@() restorePref(had, ternary(had, old)));
            global RAVENSOLVER %#ok<TLEV>
            results = {'r.status=''OPTIMAL'';','error(''gurobi:Error'',''No licence'');'};
            expected = {'gurobi','highs'};
            for k = 1:2
                folder = tempname; mkdir(folder);
                fid = fopen(fullfile(folder,'gurobi.m'),'w');
                fprintf(fid,'function r=gurobi(varargin)\n%s\nend\n',results{k});
                fclose(fid);
                addpath(folder); rehash; clear gurobi
                RAVENSOLVER = '';
                solver = getRavenSolver();
                rmpath(folder); clear gurobi; rmdir(folder,'s');
                testCase.verifyEqual(solver, expected{k});
                testCase.verifyFalse(ispref('RAVEN','solver'));
            end
            setpref('RAVEN','solver','highs'); RAVENSOLVER = '';
            testCase.verifyEqual(getRavenSolver(), 'highs');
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

function m = solverToy(rxns, mets, S, lb, ub, c)
% A model without genes that has the given stoichiometry, bounds and objective
m = struct();
m.id = 'toy'; m.name = 'toy';
m.rxns = rxns(:); m.rxnNames = rxns(:); m.mets = mets(:); m.metNames = mets(:);
m.comps = {'c'}; m.compNames = {'c'}; m.metComps = ones(numel(mets),1);
m.S = sparse(S); m.lb = lb(:); m.ub = ub(:); m.c = c(:);
m.rev = double(m.lb<0 & m.ub>0); m.b = zeros(numel(mets),1);
m.genes = cell(0,1); m.grRules = repmat({''},numel(rxns),1); m.rxnGeneMat = sparse(numel(rxns),0);
end

function restoreSolver(solver)
global RAVENSOLVER %#ok<TLEV>
RAVENSOLVER = solver;
end

function writeLines(file, lines)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function removeStandIn(folder, name)
rmpath(folder);
clear(name);
rmdir(folder, 's');
end
