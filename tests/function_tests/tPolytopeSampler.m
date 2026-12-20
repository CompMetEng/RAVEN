classdef tPolytopeSampler < RavenTestCase
% tPolytopeSampler  Tests of the changes to the vendored PolytopeSampler code
% (src/external/PolytopeSampler), called directly, not through sampleCRHMC:
% input checks, termination information, the split R-hat, random streams of
% the workers, the user-given centre and the solver threads. The solver
% files come from downloadPolytopeSolver (or from the compiler).

    properties (Access = private)
        base struct
    end

    methods (TestClassSetup)
        function addSamplerToPath(testCase)
            root = fullfile(findRAVENroot(), 'src', 'external', 'PolytopeSampler', 'resources');
            oldPath = path;
            testCase.addTeardown(@() path(oldPath));
            addpath(genpath(fullfile(root, 'code')));
            if isfolder(fullfile(root, 'bin'))
                addpath(fullfile(root, 'bin'));
            end
            [binDir, reason] = downloadPolytopeSolver('serial');
            if ~isempty(binDir)
                addpath(binDir);
            end
            testCase.assumeTrue(~isempty(binDir) || exist('PackedChol0', 'file') == 3 || exist('PackedChol0SSE', 'file') == 3, ...
                ['no compiled solver is available: ' reason]);
            clear PackedChol0 PackedChol1 PackedChol4 PackedChol0SSE PackedChol1SSE PackedChol4SSE
            b = default_options();
            b.maxTime = 60;
            testCase.base = b;
        end
    end

    methods (Test)

        % ---- input checks ------------------------------------------------

        function inconsistentDependentRowsError(testCase)
            P = struct('Aeq', sparse([1 1 0; 1 1 0; 0 1 1]), 'beq', [1; 2; 0.5], 'lb', [0;0;0], 'ub', [5;5;5]);
            [~, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'Polytope:Infeasible');
        end

        function inconsistentZeroRowError(testCase)
            P = struct('Aeq', sparse([0 0 0; 1 1 0]), 'beq', [1; 0.5], 'lb', [0;0;0], 'ub', [5;5;5]);
            [~, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'Polytope:Infeasible');
        end

        function centerRefinementRepairsASmallMissOfTheEqualityConstraints(testCase)
            pol = testCase.polytopeWithEqualities();
            testCase.assumeNotEmpty(pol.A);
            pol.center = pol.center + 1e-3 * ones(size(pol.center));
            testCase.assumeTrue(all(pol.center < pol.barrier.ub & pol.center > pol.barrier.lb));
            testCase.assumeGreaterThan(max(abs(pol.A*pol.center - pol.b)), 1e-6);
            pol.refine_center();
            testCase.verifyLessThan(max(abs(pol.A*pol.center - pol.b)), 1e-9);
        end

        function centerRefinementStopsWhenTheCenterCannotMeetTheConstraints(testCase)
            % the right-hand side asks for a point far outside the bounds
            pol = testCase.polytopeWithEqualities();
            testCase.assumeNotEmpty(pol.A);
            pol.b(1) = pol.b(1) + 1e3;
            testCase.verifyError(@() pol.refine_center(), 'Polytope:Numerical');
        end

        function consistentDependentRowsAreAccepted(testCase)
            P = struct('Aeq', sparse([1 1 0; 2 2 0; 0 1 1]), 'beq', [1; 2; 0.5], 'lb', [0;0;0], 'ub', [5;5;5]);
            [o, txt, err] = testCase.runSampler(P, 100);
            testCase.verifyEmpty(err);
            testCase.verifyFalse(contains(txt, 'Warning'));
            testCase.verifyLessThan(max(abs(P.Aeq*o.samples - P.beq), [], 'all'), 1e-9);
        end

        function infeasibleBoundsAreFlagged(testCase)
            P = struct('Aeq', sparse([1 1 0 0]), 'beq', 5, 'lb', [0;0;0;0], 'ub', [1;1;1;1]);
            [~, txt, err] = testCase.runSampler(P, 100);
            testCase.verifyTrue(~isempty(err) || contains(txt, 'violate'));
        end

        function unboundedDomainWarns(testCase)
            P = struct('Aeq', sparse([1 -1 0; 0 0 0]), 'beq', [0; 0], 'lb', [0;0;0], 'ub', [Inf;Inf;1]);
            [~, txt] = testCase.runSampler(P, 100);
            testCase.verifyTrue(contains(txt, 'unbounded'));
        end

        function domainBoundedByEqualitiesDoesNotWarn(testCase)
            P = struct('Aeq', sparse([1 1 0; 0 1 -1]), 'beq', [1; 0], 'lb', [0;0;0], 'ub', [Inf;Inf;Inf]);
            [~, txt, err] = testCase.runSampler(P, 100);
            testCase.verifyEmpty(err);
            testCase.verifyFalse(contains(txt, 'unbounded'));
        end

        % ---- termination information -------------------------------------

        function terminateFieldsWhenEnoughSamples(testCase)
            P = tPolytopeSampler.triangleBox();
            [o, txt, err] = testCase.runSampler(P, 20000, 'maxTime', 600);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(o.terminate, 1);
            testCase.verifyEqual(o.terminateReason, 'samples');
            testCase.verifyEqual(sum(o.nDraws), size(o.samples, 2));
            testCase.verifyEqual(numel(o.ess), numel(o.nDraws));
            testCase.verifyFalse(contains(txt, 'Warning'));
        end

        function maxTimeWarnsAndIsReported(testCase)
            P = tPolytopeSampler.triangleBox();
            [o, txt, err] = testCase.runSampler(P, 1e9, 'maxTime', 3);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(o.terminate, 2);
            testCase.verifyEqual(o.terminateReason, 'maxTime');
            testCase.verifyTrue(contains(txt, 'maxTime'));
        end

        function maxStepWarnsAndIsReported(testCase)
            P = tPolytopeSampler.triangleBox();
            [o, txt, err] = testCase.runSampler(P, 1e9, 'maxStep', 500);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(o.terminateReason, 'maxStep');
            testCase.verifyTrue(contains(txt, 'maxStep'));
        end

        function memoryLimitWarnsAndIsReported(testCase)
            P = tPolytopeSampler.triangleBox();
            [o, txt, err] = testCase.runSampler(P, 1e9, 'maxStep', 3000, 'MemoryStorage', ...
                struct('maxRecordsPerIndependentSample', 20, 'memoryLimit', 4000, 'thinOutput', true));
            testCase.verifyEmpty(err);
            testCase.verifyEqual(o.terminateReason, 'memory');
            testCase.verifyTrue(contains(txt, 'memory'));
        end

        function residualCheckWarnsForViolatedConstraints(testCase)
            P = struct('Aeq', sparse([1 -1 0; 0 1 -1]), 'beq', [0; 0], 'lb', [0;0;0], 'ub', [1;1;1]);
            o = testCase.runSampler(P, 200);
            bad = o;
            bad.samples(1, :) = bad.samples(1, :) + 1e-3;
            txt = evalc('check_output(bad, 200)');
            testCase.verifyTrue(contains(txt, 'violate Aeq'));
            bad = o;
            bad.samples(2, 1) = 2;
            txt = evalc('check_output(bad, 200)');
            testCase.verifyTrue(contains(txt, 'violate lb'));
        end

        % ---- split R-hat ---------------------------------------------------

        function rhatDetectsDriftThatAllChainsShare(testCase)
            s = rng; testCase.addTeardown(@() rng(s));
            rng(3);
            L = 400;
            x = repmat(linspace(0, 10, L), 1, 4) + 0.3*randn(1, 4*L);
            testCase.verifyGreaterThan(rhat(x, L*ones(1, 4)), 1.5);
        end

        function rhatOfStationaryChainsIsOne(testCase)
            s = rng; testCase.addTeardown(@() rng(s));
            rng(3);
            L = 400;
            testCase.verifyEqual(rhat(randn(1, 4*L), L*ones(1, 4)), 1, 'AbsTol', 0.03);
        end

        function rhatDetectsChainsWithDifferentMeans(testCase)
            s = rng; testCase.addTeardown(@() rng(s));
            rng(3);
            L = 400;
            testCase.verifyGreaterThan(rhat([randn(1, L) 3+randn(1, L)], [L L]), 1.5);
        end

        function rhatOfConstantCoordinateIsOne(testCase)
            testCase.verifyEqual(rhat(ones(1, 100), 100), 1);
            % constant up to rounding, with different values in the chains
            x = [5*ones(1, 200), (5 + 4*eps(5))*ones(1, 200)];
            testCase.verifyEqual(rhat(x, [200 200]), 1);
        end

        % ---- random streams --------------------------------------------------

        function randomStreamsDifferAcrossSeedsAndWorkers(testCase)
            % worker 2 of seed 1, worker 1 of seed 2 and worker 1 of seed 3 must
            % not draw the same numbers (seed + worker index would coincide)
            P = tPolytopeSampler.triangleBox();
            cfg = [1 2; 2 1; 3 1];   % seed, worker
            v = cell(1, 3);
            mockDir = fullfile(findRAVENroot(), 'tests', 'function_tests', 'test_data', 'polytope_mock');
            global LABIDX %#ok<GVMIS>
            for k = 1:3
                opts = tPolytopeSampler.withFields(testCase.base, struct('seed', cfg(k, 1), 'nWorkers', 2, 'N', 100));
                opts.presolve.logFunc = @(tag, msg) 0;
                LABIDX = cfg(k, 2);
                pol = Polytope(P, opts);
                oldWarn = warning('off', 'all');
                addpath(mockDir);
                s = Sampler(pol, opts);
                rmpath(mockDir);
                warning(oldWarn);
                v{k} = s.v;
            end
            testCase.verifyNotEqual(v{1}, v{2});
            testCase.verifyNotEqual(v{1}, v{3});
            testCase.verifyNotEqual(v{2}, v{3});
        end

        function sameSeedReproduces(testCase)
            P = tPolytopeSampler.triangleBox();
            o1 = testCase.runSampler(P, 1e9, 'seed', 7, 'maxStep', 2000);
            o2 = testCase.runSampler(P, 1e9, 'seed', 7, 'maxStep', 2000);
            testCase.verifyEqual(o1.samples, o2.samples);
        end

        % ---- special domains -----------------------------------------------

        function singlePointDomainIsReturnedInOriginalSpace(testCase)
            P = struct('Aeq', sparse([1 -1 0; 0 1 1]), 'beq', [0; 0], 'lb', [0;0;0], 'ub', [10;10;10]);
            [o, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(o.samples, zeros(3, 1));
            P = struct('lb', [2;3], 'ub', [2;3]);
            [o, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(o.samples, [2; 3]);
        end

        function userCenterWithInequalities(testCase)
            P = struct('Aineq', sparse([1 1]), 'bineq', 1, 'lb', [0;0], 'ub', [1;1], 'center', [0.2;0.2]);
            [o, ~, err] = testCase.runSampler(P, 5000);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(mean(o.samples(1, :)), 1/3, 'AbsTol', 0.03);
            testCase.verifyLessThanOrEqual(max(sum(o.samples, 1)), 1 + 1e-9);
        end

        function userCenterWithEqualities(testCase)
            P = struct('Aeq', sparse([1 -1 0; 0 1 -1]), 'beq', [0; 0], 'lb', [0;0;0], 'ub', [1;1;1], 'center', [0.5;0.5;0.5]);
            [o, ~, err] = testCase.runSampler(P, 1000);
            testCase.verifyEmpty(err);
            testCase.verifyLessThan(max(abs(P.Aeq*o.samples), [], 'all'), 1e-9);
            testCase.verifyEqual(mean(o.samples(1, :)), 0.5, 'AbsTol', 0.05);
        end

        function userCenterOutsideTheDomainErrors(testCase)
            P = struct('Aineq', sparse([1 1]), 'bineq', 1, 'lb', [0;0], 'ub', [1;1], 'center', [2;2]);
            [~, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'Polytope:Infeasible');
        end

        function boxWithoutEqualitiesWithCollapsedVariable(testCase)
            P = struct('lb', [0;0;0], 'ub', [1;1e-9;1e-3]);
            [o, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyEmpty(err);
            testCase.verifyEqual(size(o.samples, 1), 3);
        end

        % ---- round 3 reproducers ---------------------------------------------

        function userCenterNearTheBoundaryIsAccepted(testCase)
            P = struct('Aineq', sparse([1 1]), 'bineq', 1, 'lb', [0;0], 'ub', [1;1], 'center', [0.001; 0.9]);
            [o, ~, err] = testCase.runSampler(P, 500);
            testCase.verifyEmpty(err);
            testCase.verifyLessThanOrEqual(max(sum(o.samples, 1)), 1 + 1e-9);
            P = struct('Aineq', sparse([1 1 1]), 'bineq', 1, 'lb', [0;0;0], 'ub', [1;1;1], 'center', [0.001; 0.001; 0.99]);
            [~, ~, err] = testCase.runSampler(P, 500);
            testCase.verifyEmpty(err);
        end

        function userCenterThatViolatesEqualitiesErrors(testCase)
            P = struct('Aeq', sparse([1 -1 0; 0 1 -1]), 'beq', [0; 0], 'lb', [0;0;0], 'ub', [1;1;1], 'center', [0.5; 0.6; 0.5]);
            [~, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'Polytope:Infeasible');
        end

        function inconsistencyIsFoundWhenAnotherRightHandSideIsLarge(testCase)
            P = struct('Aeq', sparse([0 0 1; 1 1 0; 2 2 0]), 'beq', [1e7; 1; 2.05], 'lb', [0;0;0], 'ub', [2e7;5;5]);
            [~, ~, err] = testCase.runSampler(P, 100);
            testCase.verifyNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'Polytope:Infeasible');
        end

        function presolveToleranceDoesNotRejectAFeasibleModel(testCase)
            % rows that the presolve adds from approximate centres must not be
            % checked for exact consistency (they failed on an enzyme-constrained model)
            m = testCase.model;
            P = struct('Aeq', sparse(m.S), 'beq', zeros(size(m.S, 1), 1), 'lb', m.lb, 'ub', m.ub);
            for tol = [1e-6 1e-8 1e-10 1e-12]
                opts = testCase.base;
                opts.presolve.ipmDistanceTol = tol;
                opts.presolve.logFunc = @(tag, msg) 0;
                pol = Polytope(P, opts);
                testCase.verifyGreaterThan(pol.n, 0);
            end
        end

        function rhatIgnoresChainsWithFewDraws(testCase)
            s = rng; testCase.addTeardown(@() rng(s));
            rng(2);
            x = [randn(1, 400) randn(1, 400) randn(1, 2)];
            r = rhat(x, [400 400 2]);
            testCase.verifyEqual(r, 1, 'AbsTol', 0.05);
            testCase.verifyTrue(isnan(rhat([randn(1, 400) randn(1, 3)], [400 3])));
            testCase.verifyFalse(isnan(rhat(randn(1, 400), 400)));
        end

        function checkOutputFindsViolationInALaterBlock(testCase)
            P = struct('Aeq', sparse([1 -1]), 'beq', 0, 'lb', [0;0], 'ub', [10;10]);
            P.Aineq = []; P.bineq = [];
            o = struct('terminateReason', 'samples', 'ess', 1, 'nDraws', 2500, 'problem', struct('original', P));
            S = repmat([1; 1], 1, 2500);
            S(1, 2200) = 1.5;
            o.samples = S;
            txt = evalc('check_output(o, 2500)');
            testCase.verifyTrue(contains(txt, 'violate Aeq'));
            o.samples = repmat([1; 1], 1, 2500);
            P.Aineq = sparse([1 1]);
            P.bineq = 1.5;
            o.problem.original = P;
            txt = evalc('check_output(o, 2500)');
            testCase.verifyTrue(contains(txt, 'violate Aineq'));
        end

        function samplerRestoresTheCallersRandomStream(testCase)
            P = tPolytopeSampler.triangleBox();
            s = rng; testCase.addTeardown(@() rng(s));
            rng(11, 'twister');
            callerStream = RandStream.getGlobalStream;
            testCase.runSampler(P, 100);
            testCase.verifyTrue(RandStream.getGlobalStream == callerStream);
        end

        function unseededRunsDiffAndDoNotUseTheGlobalStream(testCase)
            P = tPolytopeSampler.triangleBox();
            s = rng; testCase.addTeardown(@() rng(s));
            rng(5, 'twister');
            before = rng;
            o1 = testCase.runSampler(P, 100, 'seed', []);
            o2 = testCase.runSampler(P, 100, 'seed', []);
            testCase.verifyEqual(rng, before);
            testCase.verifyNotEmpty(o1.opts.seed);
            testCase.verifyNotEqual(o1.opts.seed, o2.opts.seed);
            testCase.verifyNotEqual(o1.samples(:, 1:20), o2.samples(:, 1:20));
        end

        function solverThresholdReachesTheSolver(testCase)
            % threshold 0 sends every lane to double-double precision, a huge one none
            P = tPolytopeSampler.triangleBox();
            modules = {[testCase.base.module, {'DebugLogger'}]};
            o0 = testCase.runSampler(P, 1e9, 'maxStep', 200, 'module', modules, 'solverThreshold', 0);
            o1 = testCase.runSampler(P, 1e9, 'maxStep', 200, 'module', modules, 'solverThreshold', 1e9);
            testCase.verifyGreaterThan(sum(o0.numCholesky(1:end-1)), 0);
            testCase.verifyEqual(sum(o1.numCholesky(1:end-1)), 0);
        end

        function seedMustBeANonNegativeInteger(testCase)
            P = tPolytopeSampler.triangleBox();
            [~, ~, err] = testCase.runSampler(P, 100, 'seed', -3);
            testCase.verifyNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'sample:seed');
            [~, ~, err] = testCase.runSampler(P, 100, 'seed', 1.5);
            testCase.verifyEqual(err.identifier, 'sample:seed');
        end

        % ---- exactness on a known polytope -----------------------------------

        function momentsOfTheTriangleBox(testCase)
            % [0,6]^2 cut by x+y <= 10: mean 2.86275, sd 1.68056, correlation -0.11775
            P = tPolytopeSampler.triangleBox();
            m = zeros(4, 1); sd = m; cr = m;
            for s = 1:4
                o = testCase.runSampler(P, 20000, 'seed', s, 'maxTime', 300);
                c = corrcoef(o.samples');
                m(s) = mean(o.samples(1, :));
                sd(s) = std(o.samples(1, :));
                cr(s) = c(1, 2);
            end
            testCase.verifyEqual(mean(m), 2.86275, 'AbsTol', 0.04);
            testCase.verifyEqual(mean(sd), 1.68056, 'AbsTol', 0.04);
            testCase.verifyEqual(mean(cr), -0.11775, 'AbsTol', 0.04);
        end

        % ---- solver ------------------------------------------------------------

        function solverThreadsCommandsExist(testCase)
            % the build of the solver says whether it has OpenMP, and the number of
            % threads is kept between 1 and the number of lanes
            A = sparse([1 1 0 0; 0 1 1 0]);
            s = MexSolver(A, 1e-2, 4, 3);
            try
                f = s.solver;
                n = f('getThreads', s.uid);
                omp = f('hasOpenMP', s.uid);
            catch
                testCase.assumeFail('the solver files have no thread commands');
            end
            if omp
                testCase.verifyEqual(n, 3);
                s.setThreads(100);
                testCase.verifyEqual(f('getThreads', s.uid), 4);
            else
                testCase.verifyEqual(n, 1);
            end
        end

        function solverWithoutAccuracyUsesDoubleDoubleForAllLanes(testCase)
            % threshold 0 sends every lane to double-double precision; the solution
            % of the linear system must be accurate, and equal for every build of
            % the solver and every number of threads
            rng(1);
            A = sprandn(30, 60, 0.2) + [speye(30) sparse(30, 30)];
            w = exp(4*randn(4, 60));
            b = randn(4, 30);
            builds = {'serial'};
            if ~isempty(downloadPolytopeSolver('openmp', true))
                builds{end+1} = 'openmp';
            end
            x = [];
            for bd = builds
                binDir = downloadPolytopeSolver(bd{1});
                if isempty(binDir)
                    continue
                end
                addpath(binDir);
                clear PackedChol0 PackedChol1 PackedChol4 PackedChol0SSE PackedChol1SSE PackedChol4SSE
                for threads = [1 4]
                    s = MexSolver(A, 0.0, 4, threads);
                    s.setScale(w);
                    y = s.approxSolve(b);
                    for i = 1:4
                        r = A * diag(w(i, :)) * A' * y(i, :)' - b(i, :)';
                        testCase.verifyLessThan(norm(r) / norm(b(i, :)), 1e-9);
                    end
                    if isempty(x)
                        x = y;
                    else
                        testCase.verifyEqual(y, x);
                    end
                end
                rmpath(binDir);
            end
        end

    end

    methods (Access = private)

        function pol = polytopeWithEqualities(testCase)
            % six variables in [0, 5] and three independent equalities
            P = struct('Aeq', sparse([1 1 0 0 0 0; 0 1 1 0 1 0; 0 0 0 1 1 1]), 'beq', [3; 4; 5], ...
                'lb', zeros(6, 1), 'ub', 5*ones(6, 1));
            opts = tPolytopeSampler.withFields(testCase.base, struct('seed', 1));
            opts.presolve.logFunc = @(tag, msg) 0;
            pol = Polytope(P, opts);
        end

        function [o, txt, err] = runSampler(testCase, P, N, varargin)
            a = struct(varargin{:});
            if ~isfield(a, 'seed')
                a.seed = 1;
            end
            opts = tPolytopeSampler.withFields(testCase.base, a);
            o = [];
            err = [];
            txt = evalc('try, o = sample(P, N, opts); catch ME, err = ME; end');
        end
    end

    methods (Static, Access = private)
        function s = withFields(s, extra)
            % the struct s with the fields of extra set
            f = fieldnames(extra);
            for i = 1:numel(f)
                s.(f{i}) = extra.(f{i});
            end
        end

        function P = triangleBox()
            P = struct('Aineq', sparse([1 1]), 'bineq', 10, 'lb', [0;0], 'ub', [6;6]);
        end
    end
end
