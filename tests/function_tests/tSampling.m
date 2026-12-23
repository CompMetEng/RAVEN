classdef tSampling < RavenTestCase
% tSampling  Tests for the MCMC flux samplers (CRHMC, CHRR, ACHR, MVE) dispatched
% through randomSampling.
%
%   The maximum-volume ellipsoid solver is the numerical crux of CHRR, so it is
%   validated directly against analytic cases (box -> unit ball, scaled/sheared
%   box, triangle -> Steiner inellipse) before the end-to-end samplers are
%   exercised on the textbook model. All methods are LP-only, so the default
%   GLPK solver suffices (no MILP assumption needed).

    methods (Test)

        % ---- sampleMaxVolEllipse: analytic validation -------------------

        function sampleMaxVolEllipseUnitBox(testCase)
            % Box {-1 <= x_i <= 1} -> unit ball: centre 0, E*E' = I.
            A = [eye(3); -eye(3)];
            b = ones(6, 1);
            [x, E, converged] = sampleMaxVolEllipse(A, b, zeros(3, 1));
            testCase.verifyTrue(converged);
            testCase.verifyLessThan(norm(x), 1e-4);
            testCase.verifyLessThan(norm(E*E' - eye(3)), 1e-3);
        end

        function sampleMaxVolEllipseScaledBox(testCase)
            % Box {-r_i <= x_i <= r_i} -> E*E' = diag(r_i^2).
            r = [2; 0.5; 3];
            A = [eye(3); -eye(3)];
            b = [r; r];
            [x, E, converged] = sampleMaxVolEllipse(A, b, zeros(3, 1));
            testCase.verifyTrue(converged);
            testCase.verifyLessThan(norm(x), 1e-4);
            testCase.verifyLessThan(norm(E*E' - diag(r.^2)), 1e-3);
        end

        function sampleMaxVolEllipseShearedBox(testCase)
            % {-1 <= M*x <= 1} -> E*E' = inv(M)*inv(M)'.
            M = [1 0.5; 0 1];
            A = [M; -M];
            b = ones(4, 1);
            [x, E, converged] = sampleMaxVolEllipse(A, b, zeros(2, 1));
            Minv = inv(M);
            testCase.verifyTrue(converged);
            testCase.verifyLessThan(norm(x), 1e-4);
            testCase.verifyLessThan(norm(E*E' - Minv*Minv'), 1e-3);
        end

        function sampleMaxVolEllipseTriangle(testCase)
            % Standard simplex {x>=0, x1+x2<=1}: the max-area inscribed ellipse is
            % the Steiner inellipse, centred at the centroid (1/3,1/3) with
            % E2 = [[1/9,-1/18],[-1/18,1/9]] (det 1/108) -- NOT the incircle. This
            % confirms the solver maximises volume, not just the largest ball.
            A = [-1 0; 0 -1; 1 1];
            b = [0; 0; 1];
            [x, E, converged] = sampleMaxVolEllipse(A, b, [0.25; 0.25]);
            E2exp = [1/9 -1/18; -1/18 1/9];
            testCase.verifyTrue(converged);
            testCase.verifyLessThan(norm(x - [1/3; 1/3]), 1e-3);
            testCase.verifyLessThan(norm(E*E' - E2exp), 1e-3);
            testCase.verifyLessThan(abs(det(E*E') - 1/108), 1e-4);
        end

        function sampleMaxVolEllipseRejectsExterior(testCase)
            A = [eye(2); -eye(2)];
            b = ones(4, 1);
            testCase.verifyError(@() sampleMaxVolEllipse(A, b, [5; 0]), ...
                'RAVEN:sampling');
        end

        % ---- sampler implementations return diagnostics -----------------

        function sampleCHRRReturnsInfo(testCase)
            evalc('[sols, sInfo] = sampleCHRR(testCase.model, 10, 5, 20, 1);');
            nRxns = numel(testCase.model.rxns);
            testCase.verifySize(sols, [nRxns, 10]);
            testCase.verifyTrue(isfield(sInfo, 'nDimensions'));
            testCase.verifyTrue(isfield(sInfo, 'mveConverged'));
            % Samples must satisfy steady state and bounds.
            resid = testCase.model.S * sols;
            testCase.verifyLessThan(max(abs(resid(:))), 1e-6);
            testCase.verifyGreaterThanOrEqual(min(sols, [], 2), testCase.model.lb - 1e-6);
            testCase.verifyLessThanOrEqual(max(sols, [], 2), testCase.model.ub + 1e-6);
        end

        function sampleACHRReturnsSteadyState(testCase)
            lastwarn('');
            evalc('sols = sampleACHR(testCase.model, 10, 5, [], 1);');
            testCase.verifyNotEqual(tSampling.lastWarningId(), 'sampleACHR:steadyStateNotRestored');
            nRxns = numel(testCase.model.rxns);
            testCase.verifySize(sols, [nRxns, 10]);
            resid = testCase.model.S * sols;
            testCase.verifyLessThan(max(abs(resid(:))), 1e-6);
        end

        function sampleACHRKeepsSteadyStateOverManySteps(testCase)
            % The residual of S*v must stay at rounding level when the chain
            % runs for many steps: with 100 steps between samples, a step that
            % is not confined to the null space of S lets the residual grow
            % by orders of magnitude over 1000 samples.
            m = tSampling.parallelModel();
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            lastwarn('');
            evalc('sols = sampleACHR(m, 1000, 100, warmup, 1);');
            testCase.verifyNotEqual(tSampling.lastWarningId(), 'sampleACHR:steadyStateNotRestored');
            resid = m.S * sols;
            testCase.verifyLessThan(max(abs(resid(:))), 1e-9);
            testCase.verifyGreaterThanOrEqual(min(sols, [], 2), m.lb - 1e-9);
            testCase.verifyLessThanOrEqual(max(sols, [], 2), m.ub + 1e-9);
            testCase.verifyGreaterThan(std(sols(2, :)), 0.1);
        end

        function sampleACHRMovesOnModelWithFixedReaction(testCase)
            % Fixed (and thereby forced) reactions keep an exact zero step; the chain
            % must still move at (nearly) every step, stay inside the bounds
            % and keep S*v at rounding level.
            m = tSampling.fixedReactionModel();
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            lastwarn('');
            evalc('sols = sampleACHR(m, 3000, 1, warmup, 1);');
            testCase.verifyNotEqual(tSampling.lastWarningId(), 'sampleACHR:steadyStateNotRestored');
            moved = mean(any(diff(sols, 1, 2) ~= 0, 1));
            testCase.verifyGreaterThan(moved, 0.9);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-9);
            testCase.verifyGreaterThanOrEqual(min(sols, [], 2), m.lb - 1e-9);
            testCase.verifyLessThanOrEqual(max(sols, [], 2), m.ub + 1e-9);
            testCase.verifyEqual(sols([3 5], :), 700*ones(2, 3000), 'AbsTol', 1e-9);
            evalc('sols = sampleACHR(m, 300, 100, warmup, 2);');
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-9);
            testCase.verifyGreaterThan(std(sols(2, :)), 0.1);
        end

        function sampleACHRKeepsNearlyConstantReactionConstant(testCase)
            % A reaction whose warmup values differ by less than 1e-9 does not move:
            % its recorded value is the warmup mean in every sample, and the
            % steady state is kept through the other reactions.
            m = tSampling.nearlyFixedReactionModel();
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            s = rng; testCase.addTeardown(@() rng(s));
            rng(5);
            warmup(:, end) = 3 + 5e-10*rand(size(warmup, 1), 1);
            sols = sampleACHR(m, 200, 20, warmup, 1);
            testCase.verifyEqual(max(sols(end, :)) - min(sols(end, :)), 0);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-9);
            testCase.verifyGreaterThan(std(sols(2, :)), 0.1);
        end

        function sampleACHRStaysAtSteadyStateOverMillionsOfSteps(testCase)
            % One sample after two million steps: the residual of S*v must not grow
            % between recorded samples, which needs the correction every few steps
            % (a correction only before the recorded sample leaves a residual of
            % about 0.3 here).
            m = tSampling.parallelModel();
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            sols = sampleACHR(m, 1, 2e6, warmup, 1);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-9);
            testCase.verifyGreaterThanOrEqual(sols, m.lb - 1e-9);
            testCase.verifyLessThanOrEqual(sols, m.ub + 1e-9);
        end

        function sampleACHRMovesFromWarmupWithRoundingNoise(testCase)
            % Warmup values that differ from a vertex by 1e-9 to 3e-9 must not stall
            % the chain: reactions with no warmup spread get an exact zero step,
            % directions below a tolerance relative to the largest component are
            % ignored, and the correction keeps the point inside the polytope. The
            % fractions of moving steps are 0.93 to 1.00 at the first noise level and
            % 0.84 to 0.99 at the second, over five noise seeds with GLPK and with
            % HiGHS, whose warmup vertices differ; without one of these three, they
            % drop to 0.6 or below at one of the two noise levels.
            m = testCase.model;
            s = rng; testCase.addTeardown(@() rng(s));
            rng(3);
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            noise = randn(size(warmup));
            sols = sampleACHR(m, 300, 20, warmup + 1e-9*noise, 1);
            testCase.verifyGreaterThan(mean(any(diff(sols, 1, 2) ~= 0, 1)), 0.9);
            sols = sampleACHR(m, 300, 20, warmup + 3e-9*noise, 1);
            testCase.verifyGreaterThan(mean(any(diff(sols, 1, 2) ~= 0, 1)), 0.8);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-8);
        end

        function sampleACHRWarnsForWarmupThatIsInfeasibleForTheModel(testCase)
            % Warmup points of the model without the fixed ATP maintenance flux do
            % not satisfy the model with it; the samples keep a residual far above
            % rounding and sampleACHR says so.
            m = testCase.model;
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            i = find(contains(lower(m.rxns), 'atpm'), 1);
            testCase.assertNotEmpty(i);
            m.lb(i) = 20;
            m.ub(i) = 20;
            testCase.verifyWarning(@() sampleACHR(m, 200, 20, warmup, 1), ...
                'sampleACHR:steadyStateNotRestored');
        end

        function sampleACHRWarnsForNoisyWarmup(testCase)
            % Warmup values that are off by 1e-5 leave a residual above 1e-9 after
            % the clip to the bounds.
            m = testCase.model;
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            s = rng; testCase.addTeardown(@() rng(s));
            rng(3);
            noisy = warmup + 1e-5*randn(size(warmup));
            testCase.verifyWarning(@() sampleACHR(m, 300, 20, noisy, 1), ...
                'sampleACHR:steadyStateNotRestored');
        end

        function sampleACHRWarnsForNearlyDependentRows(testCase)
            % Two rows of S that differ by 1e-7 times a column: the correction
            % cannot separate them, the implied constraint is lost and the
            % residual stays near 3e-7. The feasible set is the segment between
            % the origin and [6 6 0 6 6]; the third warmup point is off that
            % segment by 3e-9 in a direction with S*d of 3e-16 or less. The warmup is
            % given here because the vertices that a solver returns for this
            % model differ.
            d = 1e-7;
            S = [1  -1      -1  0  0;
                 1  -(1+d)  -1  0  d;
                 0   1       1 -1  0;
                 0   0       0  1 -1];
            m = tSampling.modelFromMatrix(S, zeros(5, 1), [10; 6; 6; 1000; 1000]);
            evalc('warmup = sampleWarmupPoints(m, ''runParallel'', false);');
            % How well the correction works depends on the arithmetic of the
            % platform: the warning must be issued exactly when a recorded sample
            % misses S*v = 0 by more than 1e-9 (relative to max(1, max(abs(v)))).
            lastwarn('');
            evalc('sol = sampleACHR(m, 500, 100, warmup, 1);');
            [~, id] = lastwarn();
            worst = max(max(abs(m.S*sol), [], 1) ./ max(1, max(abs(sol), [], 1)));
            testCase.verifyEqual(strcmp(id, 'sampleACHR:steadyStateNotRestored'), worst > 1e-9);
        end

        % ---- randomSampling dispatch ------------------------------------

        function randomSamplingDefaultsToCRHMC(testCase)
            % without a method the sampler is CRHMC: same seed, same samples as 'crhmc'
            testCase.assumeNotEmpty(downloadPolytopeSolver('serial', true), 'no solver bundle');
            m = tSampling.parallelModel();
            evalc('[s1, ~, i1] = randomSampling(m, 20, ''seed'', 3, ''runParallel'', false);');
            evalc('s2 = randomSampling(m, 20, ''method'', ''crhmc'', ''seed'', 3, ''runParallel'', false);');
            testCase.verifyEqual(s1, s2);
            testCase.verifyTrue(isfield(i1, 'rhat'));
        end

        function randomSamplingDefaultFallsBackToACHRWithoutSolver(testCase)
            old = getenv('RAVEN_POLYTOPE_SOLVER_DIR');
            testCase.addTeardown(@() setenv('RAVEN_POLYTOPE_SOLVER_DIR', old));
            d = tempname;
            mkdir(d);
            testCase.addTeardown(@() rmdir(d, 's'));
            setenv('RAVEN_POLYTOPE_SOLVER_DIR', d);
            m = tSampling.parallelModel();
            lastwarn('');
            evalc('sDefault = randomSampling(m, 8, ''thinning'', 5, ''seed'', 3);');
            [msg, id] = lastwarn;
            testCase.verifyEqual(id, 'RAVEN:sampling');
            testCase.verifyTrue(contains(msg, 'achr'));
            evalc('sAchr = randomSampling(m, 8, ''method'', ''achr'', ''thinning'', 5, ''seed'', 3);');
            testCase.verifyEqual(sDefault, sAchr);
            % an explicit method does not fall back
            testCase.verifyError(@() randomSampling(m, 5, 'method', 'crhmc', 'seed', 1, 'runParallel', false), 'RAVEN:sampling');
        end

        function randomSamplingExplicitMethodGivesNoFallbackWarning(testCase)
            lastwarn('');
            evalc('randomSampling(testCase.model, 8, ''method'', ''achr'', ''thinning'', 5, ''seed'', 3);');
            testCase.verifyNotEqual(tSampling.lastWarningId(), 'RAVEN:sampling');
        end

        function randomSamplingCHRRDispatch(testCase)
            evalc(['sols = randomSampling(testCase.model, 10, ''method'', ''chrr'', ' ...
                '''thinning'', 5, ''nBurnin'', 20, ''seed'', 1);']);
            nRxns = numel(testCase.model.rxns);
            testCase.verifySize(sols, [nRxns, 10]);
            resid = testCase.model.S * sols;
            testCase.verifyLessThan(max(abs(resid(:))), 1e-6);
        end

        function randomSamplingCHRRWithGurobi(testCase)
            % sampleChebyshevCenter must hand Gurobi a sparse constraint
            % matrix, which Gurobi requires.
            testCase.assumeSolver('gurobi');
            evalc('setRavenSolver(''gurobi'')');
            testCase.addTeardown(@() evalc('setRavenSolver(''glpk'')'));
            evalc(['sols = randomSampling(testCase.model, 10, ''method'', ''chrr'', ' ...
                '''thinning'', 5, ''nBurnin'', 20, ''seed'', 1);']);
            testCase.verifySize(sols, [numel(testCase.model.rxns), 10]);
        end

        function randomSamplingCHRRExposesInfo(testCase)
            % The CHRR convergence diagnostics must be reachable through the
            % documented randomSampling entry point, not only sampleCHRR.
            evalc(['[sols, gr, sInfo] = randomSampling(testCase.model, 10, ' ...
                '''method'', ''chrr'', ''thinning'', 5, ''nBurnin'', 20, ''seed'', 1);']);
            testCase.verifyTrue(isfield(sInfo, 'mveConverged'));
        end

        function randomSamplingCHRRDeterministic(testCase)
            evalc(['s1 = randomSampling(testCase.model, 8, ''method'', ''chrr'', ' ...
                '''thinning'', 5, ''nBurnin'', 20, ''seed'', 42);']);
            evalc(['s2 = randomSampling(testCase.model, 8, ''method'', ''chrr'', ' ...
                '''thinning'', 5, ''nBurnin'', 20, ''seed'', 42);']);
            testCase.verifyEqual(s1, s2);
        end

        function randomSamplingCHRRVaries(testCase)
            % A correct CHRR run must mix: at least one reaction varies, and two
            % seeds give distinct sample matrices. Guards against a degenerate
            % sampler that collapses to a single point (which would still satisfy
            % S*v=0 and the bounds, and remain deterministic).
            evalc(['s1 = randomSampling(testCase.model, 50, ''method'', ''chrr'', ' ...
                '''thinning'', 5, ''nBurnin'', 20, ''seed'', 1);']);
            evalc(['s2 = randomSampling(testCase.model, 50, ''method'', ''chrr'', ' ...
                '''thinning'', 5, ''nBurnin'', 20, ''seed'', 2);']);
            testCase.verifyGreaterThan(max(std(s1, 0, 2)), 1e-3);
            testCase.verifyNotEqual(s1, s2);
        end

        % ---- CRHMC --------------------------------------------------------

        function sampleCRHMCReturnsSteadyStateWithinBounds(testCase)
            evalc('[sols, sInfo] = sampleCRHMC(testCase.model, 20, 1, ''runParallel'', false);');
            nRxns = numel(testCase.model.rxns);
            testCase.verifyEqual(size(sols, 1), nRxns);
            testCase.verifyGreaterThan(sInfo.nDimensions, 0);
            resid = testCase.model.S * sols;
            testCase.verifyLessThan(max(abs(resid(:))), 1e-6);
            testCase.verifyGreaterThanOrEqual(min(sols, [], 2), testCase.model.lb - 1e-6);
            testCase.verifyLessThanOrEqual(max(sols, [], 2), testCase.model.ub + 1e-6);
        end

        function sampleCRHMCIsUniformOnKnownPolytope(testCase)
            % R1 and R2 are uniform on [0,6]^2 cut by R1+R2 <= 10 (EX_in).
            % The exact mean of R1 is 2.862 and its standard deviation 1.681.
            m = tSampling.parallelModel();
            evalc('sols = sampleCRHMC(m, 3000, 4, ''runParallel'', false);');
            testCase.verifyEqual(mean(sols(2, :)), 2.862, 'AbsTol', 0.2);
            testCase.verifyEqual(std(sols(2, :)), 1.681, 'AbsTol', 0.12);
            r = corrcoef(sols(2, :), sols(3, :));
            testCase.verifyEqual(r(1, 2), -0.119, 'AbsTol', 0.12);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function sampleCRHMCHandlesFixedReaction(testCase)
            m = tSampling.fixedReactionModel();
            evalc('sols = sampleCRHMC(m, 200, 1, ''runParallel'', false);');
            testCase.verifyEqual(sols([3 5], :), 700*ones(2, size(sols, 2)), 'AbsTol', 1e-5);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
            testCase.verifyGreaterThan(std(sols(2, :)), 1);
        end

        function sampleCRHMCReturnsTerminationAndDiagnostics(testCase)
            m = tSampling.parallelModel();
            evalc('[sols, sInfo] = sampleCRHMC(m, 1000, 3, ''runParallel'', false);');
            % the sampler stops when the estimated effective sample size reaches
            % 1000, so the number of draws can be a few percent below it
            testCase.verifyEqual(size(sols, 1), 4);
            testCase.verifyGreaterThan(size(sols, 2), 800);
            testCase.verifyEqual(sInfo.terminate, 1);
            testCase.verifyEqual(sInfo.terminateReason, {'samples'});
            testCase.verifyEqual(numel(sInfo.ess), numel(sInfo.nDraws));
            testCase.verifyGreaterThan(sum(sInfo.ess), 800);
            testCase.verifySize(sInfo.rhat, [4 1]);
            testCase.verifyEqual(sInfo.rhatMax, max(sInfo.rhat));
            testCase.verifyLessThan(sInfo.rhatMax, 1.05);
            testCase.verifyEqual(sInfo.nSamplesDrawn, sum(sInfo.nDraws));
            testCase.verifyEqual(size(sols, 2), min(1000, sum(sInfo.nDraws)));
            testCase.verifyTrue(ismember(sInfo.solverBuild, {'serial', 'openmp'}));
        end

        function sampleCRHMCWarnsWhenItStopsEarly(testCase)
            m = tSampling.parallelModel();
            testCase.verifyWarning(@() sampleCRHMC(m, 100000, 1, 'maxStep', 300, 'runParallel', false), ...
                'sample:terminate');
            warning('off', 'sample:terminate');
            testCase.addTeardown(@() warning('on', 'sample:terminate'));
            [~, sInfo] = sampleCRHMC(m, 100000, 1, 'maxStep', 300, 'runParallel', false);
            testCase.verifyEqual(sInfo.terminateReason, {'maxStep'});
            testCase.verifyEqual(sInfo.terminate, 2);
        end

        function sampleCRHMCErrorsOnInfeasibleModel(testCase)
            % R1 must carry at least 5, but EX_in supplies at most 1
            m = tSampling.parallelModel();
            m.ub(1) = 1;
            m.lb(2) = 5;
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'runParallel', false), 'RAVEN:sampling');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'minFluxWidth', 0), 'RAVEN:sampling');
        end

        function sampleCRHMCChecksArguments(testCase)
            m = tSampling.parallelModel();
            testCase.verifyError(@() sampleCRHMC(m, 5, -1), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'solverBuild', 'gpu'), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'minFluxWidth', -1), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'solverThreshold', -1), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'fluxBounds', zeros(3, 2)), 'RAVEN:badInput');
        end

        function sampleCRHMCFixesReactionsWithSmallRange(testCase)
            % TH can carry at most 1e-8; it is fixed to one value that is
            % feasible, and the others are sampled as without it
            m = tSampling.thinReactionModel(1e-8);
            evalc('[sols, sInfo] = sampleCRHMC(m, 500, 2, ''runParallel'', false);');
            testCase.verifyEqual(sInfo.fixedRxns, 5);
            testCase.verifyEqual(max(sols(5, :)) - min(sols(5, :)), 0);
            testCase.verifyGreaterThanOrEqual(sols(5, 1), 0);
            testCase.verifyLessThanOrEqual(sols(5, 1), 1e-8);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
            testCase.verifyEqual(mean(sols(2, :)), 2.862, 'AbsTol', 0.35);
            testCase.verifySize(sInfo.fluxBounds, [5 2]);
        end

        function sampleCRHMCMinFluxWidthZeroSamplesExactPolytope(testCase)
            % without the fix, the reaction with the range of 1e-7 moves
            m = tSampling.thinReactionModel(1e-7);
            evalc('[sols, sInfo] = sampleCRHMC(m, 500, 2, ''minFluxWidth'', 0, ''runParallel'', false);');
            testCase.verifyEmpty(sInfo.fixedRxns);
            testCase.verifyEmpty(sInfo.fluxBounds);
            testCase.verifyGreaterThan(std(sols(5, :)), 1e-9);
            testCase.verifyGreaterThanOrEqual(min(sols(5, :)), -1e-9);
            testCase.verifyLessThanOrEqual(max(sols(5, :)), 1e-7 + 1e-9);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function getAllowedBoundsVerifyEndsKeepsTheRanges(testCase)
            % skipping the programs of ends that a solution has at the model
            % bound saves programs and changes no end by more than 1e-8
            m = testCase.model;
            m.b = zeros(numel(m.mets), 1);
            idx = 1:min(150, numel(m.rxns));
            [mn0, mx0, ~, n0] = getAllowedBounds(m, 'rxns', idx, 'runParallel', false);
            [mn1, mx1, fl1, n1] = getAllowedBounds(m, 'rxns', idx, 'runParallel', false, 'verifyEnds', true);
            testCase.verifyEqual(n0, 2*numel(idx));
            testCase.verifyLessThan(n1, n0);
            testCase.verifyEqual(mn1, mn0, 'AbsTol', 1e-8);
            testCase.verifyEqual(mx1, mx0, 'AbsTol', 1e-8);
            testCase.verifyEqual(size(fl1), [numel(idx) 2]);
            % an end that is skipped is the model bound
            skipped = abs(mn1 - mn0) > 0;
            testCase.verifyTrue(all(mn1(skipped) == m.lb(idx(skipped))));
        end

        function getAllowedBoundsVerifyEndsOnAKnownModel(testCase)
            % EX_in and EX_out are at their lower bound 0 in the first solution
            m = tSampling.parallelModel();
            [mn, mx, ~, n] = getAllowedBounds(m, 'runParallel', false, 'verifyEnds', true);
            testCase.verifyEqual(mn, [0; 0; 0; 0], 'AbsTol', 1e-9);
            testCase.verifyEqual(mx, [10; 6; 6; 10], 'AbsTol', 1e-9);
            testCase.verifyLessThan(n, 8);
        end

        function sampleCRHMCUsesGivenFluxBounds(testCase)
            % the given ranges replace the first flux variability analysis: TH is
            % fixed by its given range
            m = tSampling.thinReactionModel(1e-8);
            [mn, mx] = getAllowedBounds(m, 'runParallel', false);
            fb = [mn(:), mx(:)];
            evalc('[sols, sInfo] = sampleCRHMC(m, 200, 1, ''fluxBounds'', fb, ''runParallel'', false);');
            testCase.verifyEqual(sInfo.fvaTime, 0);
            testCase.verifyEqual(sInfo.fixedRxns, 5);
            testCase.verifyEqual(sInfo.fluxBounds, fb);
            testCase.verifyEqual(max(sols(5, :)) - min(sols(5, :)), 0);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function sampleCRHMCFreesOnlyTheBlockedReactionThatTakesRangeAway(testCase)
            % T is reported as blocked but is coupled to the wide W by 1e-8: fixing
            % it would take the range of EX_in and W. T2 is a true thin reaction of
            % the same kind. T is freed alone; the three blocked B reactions stay fixed.
            m = tSampling.coupledBlockedModel();
            fb = [zeros(9, 1), 10*ones(9, 1)];
            fb([3 6], 2) = [0; 1e-7];
            fb(7:9, :) = 0;
            evalc('[~, sInfo] = sampleCRHMC(m, 200, 1, ''fluxBounds'', fb, ''runParallel'', false);');
            testCase.verifyEqual(sInfo.fixedRxns(:)', 7:9);
            testCase.verifyEqual(sInfo.thinFreeRxns(:)', [3 6]);
        end

        function sampleCRHMCClampsTheMaximumToTheMinimumAndAcceptsItsOwnRanges(testCase)
            m = tSampling.thinReactionModel(1e-8);
            evalc('[~, sInfo] = sampleCRHMC(m, 100, 1, ''runParallel'', false);');
            testCase.verifyGreaterThanOrEqual(sInfo.fluxBounds(:, 2), sInfo.fluxBounds(:, 1));
            % the ranges are accepted again, also with a maximum equal to a minimum
            fb = sInfo.fluxBounds;
            fb(5, 2) = fb(5, 1);
            evalc('[~, sInfo2] = sampleCRHMC(m, 100, 1, ''fluxBounds'', fb, ''runParallel'', false);');
            testCase.verifyEqual(sInfo2.fluxBounds, fb);
        end

        function sampleCRHMCDoesNotFixAReactionThatTheGivenRangesCallThin(testCase)
            % ranges that make the wide R1 look thin would collapse EX_in, R2
            % and EX_out too: R1 is not fixed
            m = tSampling.parallelModel();
            [mn, mx] = getAllowedBounds(m, 'runParallel', false);
            fb = [mn(:), mx(:)];
            fb(2, :) = [3 3 + 1e-8];
            evalc('[sols, sInfo] = sampleCRHMC(m, 300, 1, ''fluxBounds'', fb, ''runParallel'', false);');
            testCase.verifyEmpty(sInfo.fixedRxns);
            testCase.verifyEqual(sInfo.thinFreeRxns, 2);
            testCase.verifyGreaterThan(max(sols(2, :)) - min(sols(2, :)), 4);
        end

        function sampleCRHMCIsUniformOnKnownPolytopeWithEveryBuild(testCase)
            m = tSampling.parallelModel();
            builds = {'serial'};
            if ~isempty(downloadPolytopeSolver('openmp', true))
                builds{end+1} = 'openmp';
            end
            for b = builds
                evalc('sols = sampleCRHMC(m, 3000, 4, ''solverBuild'', b{1}, ''runParallel'', false);');
                testCase.verifyEqual(mean(sols(2, :)), 2.862, 'AbsTol', 0.2, b{1});
                testCase.verifyEqual(std(sols(2, :)), 1.681, 'AbsTol', 0.12, b{1});
                r = corrcoef(sols(2, :), sols(3, :));
                testCase.verifyEqual(r(1, 2), -0.119, 'AbsTol', 0.12, b{1});
            end
        end

        function sampleCRHMCSolverBuildOption(testCase)
            m = tSampling.parallelModel();
            evalc('[~, sInfo] = sampleCRHMC(m, 20, 1, ''solverBuild'', ''serial'', ''runParallel'', false);');
            testCase.verifyEqual(sInfo.solverBuild, 'serial');
            testCase.verifyEqual(sInfo.threads, 1);
            if isempty(downloadPolytopeSolver('openmp', true))
                testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'solverBuild', 'openmp', 'runParallel', false), 'RAVEN:sampling');
            else
                evalc('[~, sInfo] = sampleCRHMC(m, 20, 1, ''solverBuild'', ''openmp'', ''threads'', 2, ''runParallel'', false);');
                testCase.verifyEqual(sInfo.solverBuild, 'openmp');
                testCase.verifyEqual(sInfo.threads, 2);
                evalc('[~, sInfo] = sampleCRHMC(m, 20, 1, ''solverBuild'', ''auto'', ''runParallel'', false);');
                testCase.verifyEqual(sInfo.solverBuild, 'openmp');
            end
        end

        function sampleCRHMCSerialAndOpenMPGiveTheSameSamples(testCase)
            % solverThreshold 0 puts every lane in double-double precision, which
            % is the part that runs in threads
            testCase.assumeNotEmpty(downloadPolytopeSolver('openmp', true), 'no OpenMP build for this platform');
            args = {20, 5, 'maxStep', 150, 'solverThreshold', 0, 'minFluxWidth', 0, 'runParallel', false};
            evalc('[s1, i1] = sampleCRHMC(testCase.model, args{:}, ''solverBuild'', ''serial'');');
            evalc('[s2, i2] = sampleCRHMC(testCase.model, args{:}, ''solverBuild'', ''openmp'', ''threads'', 4);');
            evalc('[s3, i3] = sampleCRHMC(testCase.model, args{:}, ''solverBuild'', ''openmp'', ''threads'', 2);');
            testCase.verifyEqual(i1.solverBuild, 'serial');
            testCase.verifyEqual(i2.threads, 4);
            testCase.verifyEqual(s1, s2);
            testCase.verifyEqual(s1, s3);
            testCase.verifyEqual(i1.nDraws, i2.nDraws);
        end

        function sampleCRHMCSolverThresholdIsUsed(testCase)
            % A threshold of 0 sends every lane of the solver to double-double
            % precision and 1e9 none, which are different computations: the same
            % seed gives different samples (the count of double-double
            % factorisations is tested in tPolytopeSampler). Both are valid.
            m = tSampling.parallelModel();
            evalc('[s1, i1] = sampleCRHMC(m, 200, 3, ''solverThreshold'', 0, ''runParallel'', false);');
            evalc('[s2, i2] = sampleCRHMC(m, 200, 3, ''solverThreshold'', 1e9, ''runParallel'', false);');
            evalc('[s3, ~] = sampleCRHMC(m, 200, 3, ''solverThreshold'', 1e9, ''runParallel'', false);');
            testCase.verifyEqual(s2, s3);
            testCase.verifyNotEqual(s1, s2);
            testCase.verifyLessThan(max(abs(m.S * s1), [], 'all'), 1e-6);
            testCase.verifyLessThan(max(abs(m.S * s2), [], 'all'), 1e-6);
            testCase.verifyEqual(i1.terminate, 1);
            testCase.verifyEqual(i2.terminate, 1);
        end

        function sampleCRHMCWithWorkersUsesIndependentStreams(testCase)
            testCase.assumeTrue(~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox'), ...
                'needs the Parallel Computing Toolbox');
            m = tSampling.parallelModel();
            try
                evalc('[sols, sInfo] = sampleCRHMC(m, 2000, 3, ''nWorkers'', 2, ''runParallel'', false);');
            catch err
                testCase.assumeFail(['no parallel pool: ' err.message]);
            end
            testCase.addTeardown(@() delete(gcp('nocreate')));
            testCase.verifyEqual(numel(sInfo.terminate), 2);
            testCase.verifyEqual(numel(sInfo.terminateReason), 2);
            % a worker that stops because another one did can have a single chain
            testCase.verifyGreaterThanOrEqual(numel(sInfo.nDraws), 5);
            testCase.verifyEqual(size(sols, 2), min(2000, sum(sInfo.nDraws)));
            % every chain of both workers contributes
            testCase.verifyEqual(sum(sInfo.nReturned), size(sols, 2));
            testCase.verifyGreaterThan(min(sInfo.nReturned(sInfo.nDraws > 0)), 0);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
            testCase.verifyEqual(mean(sols(2, :)), 2.862, 'AbsTol', 0.25);
            % the chains of one worker are independent streams
            n = sInfo.nDraws;
            k = min(n(1:2));
            testCase.verifyNotEqual(sols(2, 1:k), sols(2, n(1) + (1:k)));
        end

        function solverBundlesOfTheManifestMatchTheRelease(testCase)
            % Downloads every bundle that the toolbox-assets manifest lists for the
            % PolytopeSampler and compares size and sha256 with the entry; the VERSION
            % file inside must read the version of downloadPolytopeSolver. Needs the
            % network: skipped unless RAVEN_ASSETS_MANIFEST names a manifest.json.
            mf = getenv('RAVEN_ASSETS_MANIFEST');
            testCase.assumeNotEmpty(mf, 'RAVEN_ASSETS_MANIFEST is not set');
            testCase.assumeTrue(isfile(mf), 'RAVEN_ASSETS_MANIFEST is not a file');
            code = fileread(which('downloadPolytopeSolver'));
            tok = regexp(code, 'version\s*=\s*''([^'']+)''\s*;', 'tokens', 'once');
            testCase.assertNotEmpty(tok);
            version = tok{1};
            man = jsondecode(fileread(mf));
            n = 0;
            for key = {'polytopesampler', 'polytopesampler_openmp'}
                entry = tSampling.manifestEntry(man, strrep(key{1}, '_', '-'));
                testCase.assertNotEmpty(entry, ['no manifest entry ' key{1}]);
                testCase.verifyEqual(entry.version, version, key{1});
                plats = fieldnames(entry.platforms);
                for k = 1:numel(plats)
                    a = entry.platforms.(plats{k});
                    label = [key{1} ' ' plats{k}];
                    d = tempname;
                    mkdir(d);
                    testCase.addTeardown(@() rmdir(d, 's'));
                    zipFile = fullfile(d, 'bundle.zip');
                    websave(zipFile, a.url);
                    info = dir(zipFile);
                    testCase.verifyEqual(info.bytes, a.bytes, label);
                    testCase.verifyEqual(tSampling.sha256Of(zipFile), lower(a.sha256), label);
                    unzip(zipFile, fullfile(d, 'x'));
                    vf = dir(fullfile(d, 'x', '**', 'VERSION'));
                    testCase.verifyNotEmpty(vf, [label ': no VERSION file']);
                    if ~isempty(vf)
                        testCase.verifyEqual(strtrim(fileread(fullfile(vf(1).folder, vf(1).name))), version, label);
                    end
                    n = n + 1;
                end
            end
            testCase.verifyGreaterThanOrEqual(n, 5);
        end

        function sampleCRHMCAutoUsesTheSerialBuildIfTheOpenMPFilesDoNotLoad(testCase)
            testCase.assumeTrue(isunix && ~ismac, 'the OpenMP build is for Linux');
            serialDir = downloadPolytopeSolver('serial', true);
            testCase.assumeNotEmpty(serialDir, 'no serial solver bundle');
            old = getenv('RAVEN_POLYTOPE_SOLVER_DIR');
            testCase.addTeardown(@() setenv('RAVEN_POLYTOPE_SOLVER_DIR', old));
            d = tempname;
            mkdir(fullfile(d, 'openmp'));
            testCase.addTeardown(@() rmdir(d, 's'));
            copyfile(serialDir, fullfile(d, 'serial'));
            % files that exist but cannot be loaded
            for name = {'cpuInfo', 'PackedChol0', 'PackedChol1', 'PackedChol4', 'PackedChol0SSE', 'PackedChol1SSE', 'PackedChol4SSE'}
                fid = fopen(fullfile(d, 'openmp', [name{1} '.' mexext]), 'w');
                fprintf(fid, 'not a shared library');
                fclose(fid);
            end
            fid = fopen(fullfile(d, 'openmp', 'VERSION'), 'w');
            fprintf(fid, 'v1\n');
            fclose(fid);
            setenv('RAVEN_POLYTOPE_SOLVER_DIR', d);
            clear downloadPolytopeSolver
            m = tSampling.parallelModel();
            lastwarn('');
            evalc('[s1, ~, i1] = randomSampling(m, 20, ''method'', ''crhmc'', ''seed'', 4, ''runParallel'', false);');
            testCase.verifyEqual(i1.solverBuild, 'serial');
            [~, id] = lastwarn;
            testCase.verifyEqual(id, 'RAVEN:sampling');
            evalc('s2 = sampleCRHMC(m, 20, 4, ''solverBuild'', ''serial'', ''runParallel'', false);');
            testCase.verifyEqual(s1, s2);
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'solverBuild', 'openmp', 'runParallel', false), 'RAVEN:sampling');
            clear downloadPolytopeSolver
        end

        function downloadPolytopeSolverUsesLocalFolder(testCase)
            % RAVEN_POLYTOPE_SOLVER_DIR replaces the download, with unpacked files or with the bundle
            old = getenv('RAVEN_POLYTOPE_SOLVER_DIR');
            testCase.addTeardown(@() setenv('RAVEN_POLYTOPE_SOLVER_DIR', old));
            d = tempname;
            mkdir(d);
            testCase.addTeardown(@() rmdir(d, 's'));
            setenv('RAVEN_POLYTOPE_SOLVER_DIR', d);
            testCase.verifyEmpty(downloadPolytopeSolver('serial', true));
            % a folder without solver files is not used
            mkdir(fullfile(d, 'serial'));
            [b, reason] = downloadPolytopeSolver('serial', true);
            testCase.verifyEmpty(b);
            testCase.verifyTrue(contains(reason, 'no solver files'));
            tSampling.fakeSolverFile(fullfile(d, 'serial'));
            testCase.verifyEqual(downloadPolytopeSolver('serial'), fullfile(d, 'serial'));
            testCase.verifyError(@() downloadPolytopeSolver('fast'), 'RAVEN:badInput');
            if isunix && ~ismac
                src = tempname;
                mkdir(src);
                testCase.addTeardown(@() rmdir(src, 's'));
                tSampling.fakeSolverFile(src);
                zip(fullfile(d, 'polytopesampler-openmp-v1-linux-x86_64.zip'), '*', src);
                clear downloadPolytopeSolver
                binDir = downloadPolytopeSolver('openmp');
                testCase.verifyTrue(isfile(fullfile(binDir, 'VERSION')));
                % the same process uses the same folder, a new session a new one
                testCase.verifyEqual(downloadPolytopeSolver('openmp'), binDir);
                clear downloadPolytopeSolver
                binDir2 = downloadPolytopeSolver('openmp');
                testCase.verifyNotEqual(binDir2, binDir);
                rmdir(binDir, 's');
                rmdir(binDir2, 's');
            end
        end

        function downloadPolytopeSolverCorruptLocalBundleGivesEmptyAndWarning(testCase)
            testCase.assumeTrue(isunix && ~ismac, 'the bundle name is that of Linux');
            old = getenv('RAVEN_POLYTOPE_SOLVER_DIR');
            testCase.addTeardown(@() setenv('RAVEN_POLYTOPE_SOLVER_DIR', old));
            d = tempname;
            mkdir(d);
            testCase.addTeardown(@() rmdir(d, 's'));
            fid = fopen(fullfile(d, 'polytopesampler-v1-linux-x86_64.zip'), 'w');
            fwrite(fid, uint8(1:200));
            fclose(fid);
            setenv('RAVEN_POLYTOPE_SOLVER_DIR', d);
            clear downloadPolytopeSolver
            testCase.verifyWarning(@() downloadPolytopeSolver('serial'), 'RAVEN:sampling');
            clear downloadPolytopeSolver
            warning('off', 'RAVEN:sampling');
            testCase.addTeardown(@() warning('on', 'RAVEN:sampling'));
            [b, reason] = downloadPolytopeSolver('serial');
            testCase.verifyEmpty(b);
            testCase.verifyTrue(contains(reason, 'cannot unpack'));
        end

        function downloadPolytopeSolverIgnoresBlanksAroundTheVariable(testCase)
            old = getenv('RAVEN_POLYTOPE_SOLVER_DIR');
            testCase.addTeardown(@() setenv('RAVEN_POLYTOPE_SOLVER_DIR', old));
            d = tempname;
            mkdir(fullfile(d, 'serial'));
            testCase.addTeardown(@() rmdir(d, 's'));
            tSampling.fakeSolverFile(fullfile(d, 'serial'));
            setenv('RAVEN_POLYTOPE_SOLVER_DIR', ['  ' d '  ']);
            testCase.verifyEqual(downloadPolytopeSolver('serial', true), fullfile(d, 'serial'));
        end

        function sampleCRHMCNamesTheCauseWhenTheSolverIsMissing(testCase)
            % a folder without any bundle: the error names the cause and the variable
            for name = {'solverBuild', 'serial'; 'solverBuild', 'openmp'}'
                old = getenv('RAVEN_POLYTOPE_SOLVER_DIR');
                d = tempname;
                mkdir(d);
                setenv('RAVEN_POLYTOPE_SOLVER_DIR', d);
                cleaner = onCleanup(@() tSampling.restoreSolverDir(old, d)); %#ok<NASGU>
                root = fullfile(findRAVENroot(), 'src', 'external', 'PolytopeSampler', 'resources', 'bin');
                testCase.assumeEmpty(dir(fullfile(root, 'PackedChol0*')), 'solver files were compiled into the RAVEN folder');
                warning('off', 'RAVEN:sampling');
                try
                    sampleCRHMC(tSampling.parallelModel(), 5, 1, name{:}, 'runParallel', false);
                    msg = '';
                catch ME
                    testCase.verifyEqual(ME.identifier, 'RAVEN:sampling');
                    msg = ME.message;
                end
                warning('on', 'RAVEN:sampling');
                % the OpenMP build exists only on Linux; elsewhere the message names that instead
                if strcmp(name{2}, 'serial') || strcmp(computer('arch'), 'glnxa64')
                    testCase.verifyTrue(contains(msg, 'RAVEN_POLYTOPE_SOLVER_DIR'), msg);
                end
                testCase.verifyTrue(contains(msg, 'solver'), msg);
                clear cleaner
            end
        end

        function sampleCRHMCErrorsOnUnboundedPolytope(testCase)
            m = tSampling.parallelModel();
            m.ub(:) = Inf;
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'runParallel', false), 'RAVEN:sampling');
        end

        function sampleCRHMCDoesNotChangeThePath(testCase)
            before = path;
            evalc('sampleCRHMC(tSampling.parallelModel(), 10, 1, ''runParallel'', false);');
            testCase.verifyEqual(path, before);
            testCase.verifyEmpty(which('Hamiltonian'));
        end

        function randomSamplingCRHMCDispatch(testCase)
            evalc('[sols, gr, sInfo] = randomSampling(testCase.model, 10, ''method'', ''crhmc'', ''seed'', 1, ''runParallel'', false);');
            testCase.verifyEqual(size(sols, 1), numel(testCase.model.rxns));
            testCase.verifyEmpty(gr);
            testCase.verifyTrue(isfield(sInfo, 'rhatMax'));
            testCase.verifyLessThan(max(abs(testCase.model.S * sols), [], 'all'), 1e-6);
        end

        function randomSamplingCRHMCDeterministic(testCase)
            m = tSampling.parallelModel();
            evalc('s1 = randomSampling(m, 20, ''method'', ''crhmc'', ''seed'', 7, ''runParallel'', false);');
            evalc('s2 = randomSampling(m, 20, ''method'', ''crhmc'', ''seed'', 7, ''runParallel'', false);');
            evalc('s3 = randomSampling(m, 20, ''method'', ''crhmc'', ''seed'', 8, ''runParallel'', false);');
            testCase.verifyEqual(s1, s2);
            testCase.verifyNotEqual(s1, s3);
        end

        function randomSamplingCRHMCForwardsTheSamplerOptions(testCase)
            m = tSampling.parallelModel();
            evalc('[~, ~, i1] = randomSampling(m, 100000, ''method'', ''crhmc'', ''seed'', 1, ''runParallel'', false, ''maxStep'', 200, ''solverBuild'', ''serial'', ''threads'', 1, ''solverThreshold'', 1e-1, ''minFluxWidth'', 0, ''nWorkers'', 1, ''maxTime'', 30);');
            % maxStep ends the run after 200 steps; if it were not forwarded, the
            % run would stop at maxTime (30 s) with another reason, and fail
            testCase.verifyEqual(i1.terminateReason, {'maxStep'});
            testCase.verifyEqual(i1.solverBuild, 'serial');
            testCase.verifyEmpty(i1.thinFreeRxns);
            testCase.verifyEmpty(i1.fixedRxns);
            fb = [0 10; 0 6; 0 6; 0 10];
            evalc('[~, ~, i2] = randomSampling(m, 50, ''method'', ''crhmc'', ''seed'', 1, ''runParallel'', false, ''fluxBounds'', fb);');
            testCase.verifyEqual(i2.fluxBounds, fb);
            % the options reach the argument checks of sampleCRHMC
            testCase.verifyError(@() randomSampling(m, 10, 'method', 'crhmc', 'maxTime', -1), 'RAVEN:badInput');
            testCase.verifyError(@() randomSampling(m, 10, 'method', 'crhmc', 'nWorkers', 0), 'RAVEN:badInput');
            testCase.verifyError(@() randomSampling(m, 10, 'method', 'crhmc', 'solverThreshold', -1), 'RAVEN:badInput');
        end

        function randomSamplingIgnoresCRHMCOptionsForOtherMethods(testCase)
            m = tSampling.parallelModel();
            testCase.verifyWarning(@() randomSampling(m, 10, 'method', 'achr', 'seed', 1, 'maxTime', 5), 'RAVEN:ignoredArgument');
            testCase.verifyWarningFree(@() randomSampling(m, 10, 'method', 'achr', 'seed', 1));
        end

        function sampleCRHMCReturnsExactlyNSamplesFromEveryChain(testCase)
            m = tSampling.parallelModel();
            evalc('[s1, i1] = sampleCRHMC(m, 8, 5, ''runParallel'', false);');
            evalc('[s2, i2] = sampleCRHMC(m, 8, 5, ''runParallel'', false);');
            % the sampler can draw a few percent fewer than requested; the
            % selection is only used when it draws more (see selectCRHMCDraws
            % for its direct tests)
            testCase.assumeGreaterThan(i1.nSamplesDrawn, 8);
            testCase.verifyEqual(size(s1, 2), 8);
            testCase.verifyEqual(sum(i1.nReturned), 8);
            testCase.verifyEqual(numel(i1.nReturned), numel(i1.nDraws));
            testCase.verifyLessThanOrEqual(i1.nReturned, i1.nDraws);
            full = i1.nReturned < i1.nDraws;
            if any(full)
                testCase.verifyLessThanOrEqual(max(i1.nReturned(full)) - min(i1.nReturned(full)), 1);
            end
            testCase.verifyEqual(numel(i1.ess), numel(i1.nDraws));
            testCase.verifyEqual(s1, s2);
            testCase.verifyEqual(i1.nReturned, i2.nReturned);
        end

        function selectCRHMCDrawsReturnsEverythingWhenThereAreFewDraws(testCase)
            testCase.verifyEqual(selectCRHMCDraws([3 4], 7), 1:7);
            testCase.verifyEqual(selectCRHMCDraws([3 4], 10), 1:7);
            testCase.verifyEqual(selectCRHMCDraws([0 0], 5), zeros(1, 0));
        end

        function selectCRHMCDrawsSharesTheQuotaOfAShortChain(testCase)
            % chain 1 has 4 draws and returns all of them, the others return 5, 5 and 6
            cols = selectCRHMCDraws([4 10 10 10], 20);
            testCase.verifyEqual(cols, [1 2 3 4, 6 8 10 12 14, 16 18 20 22 24, 25 27 29 30 32 34]);
        end

        function selectCRHMCDrawsGivesEqualChainsQuotasThatDifferByOne(testCase)
            % quotas 2, 3 and 3, evenly spaced in every chain
            cols = selectCRHMCDraws([3 3 3], 8);
            testCase.verifyEqual(cols, [1 3, 4 5 6, 7 8 9]);
        end

        function selectCRHMCDrawsWithFewerSamplesThanChainsUsesTheLastChains(testCase)
            testCase.verifyEqual(selectCRHMCDraws([5 5 5 5], 2), [13 18]);
        end

        function selectCRHMCDrawsSkipsAChainWithoutDraws(testCase)
            testCase.verifyEqual(selectCRHMCDraws([0 5], 3), [1 3 5]);
        end

        function selectCRHMCDrawsKeepsTheDrawOrderAndTheQuotasWithinOne(testCase)
            nDraws = [7 20 20 20 20 9];
            cols = selectCRHMCDraws(nDraws, 50);
            testCase.verifyEqual(numel(cols), 50);
            testCase.verifyTrue(all(diff(cols) > 0));
            testCase.verifyGreaterThanOrEqual(cols(1), 1);
            testCase.verifyLessThanOrEqual(cols(end), sum(nDraws));
            edges = [0, cumsum(nDraws)];
            n = zeros(size(nDraws));
            for c = 1:numel(nDraws)
                n(c) = nnz(cols > edges(c) & cols <= edges(c+1));
            end
            testCase.verifyEqual(n, [7 8 9 9 9 8]);
            full = n < nDraws; % chains that are not short of draws
            testCase.verifyLessThanOrEqual(max(n(full)) - min(n(full)), 1);
        end

        function sampleCRHMCDimensionIsTheDimensionOfThePolytope(testCase)
            m = tSampling.parallelModel();
            evalc('[~, sInfo] = sampleCRHMC(m, 20, 1, ''runParallel'', false);');
            % R1 and R2 are free, EX_in and EX_out follow from them
            testCase.verifyEqual(sInfo.dimension, 2);
            testCase.verifyGreaterThanOrEqual(sInfo.nDimensions, sInfo.dimension);
        end

        function sampleCRHMCKeepsAThinReactionThatIsCoupledToAWideOne(testCase)
            % U is 1e-7 times R1 (an enzyme usage). Its range is 6e-7, but fixing it
            % would fix R1, which can carry up to 6: U stays free, and the
            % thin reaction TH (no coupling) is fixed
            m = tSampling.enzymeUsageModel(1e-7);
            evalc('[sols, sInfo] = sampleCRHMC(m, 600, 1, ''runParallel'', false);');
            testCase.verifyEmpty(sInfo.fixedRxns);
            testCase.verifyEqual(sInfo.thinFreeRxns, 5);
            testCase.verifyLessThan(min(sols(2, :)), 0.5);
            testCase.verifyGreaterThan(max(sols(2, :)), 5.5);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function sampleCRHMCDoesNotFallBackWhenTheExactTreatmentWorks(testCase)
            m = tSampling.enzymeUsageModel(1e-7);
            testCase.verifyWarningFree(@() tSampling.quiet(@() sampleCRHMC(m, 200, 1, 'runParallel', false)));
            [sols, sInfo] = tSampling.quiet(@() sampleCRHMC(m, 200, 1, 'runParallel', false));
            [sols2, sInfo2] = tSampling.quiet(@() sampleCRHMC(m, 200, 1, 'runParallel', false, 'fallback', false));
            testCase.verifyFalse(sInfo.fallback);
            testCase.verifyEmpty(sInfo.fallbackReason);
            testCase.verifyEqual(sInfo.thinFreeRxns, 5);
            testCase.verifyEqual(sols2, sols);
            testCase.verifyFalse(sInfo2.fallback);
        end

        function sampleCRHMCFixesTheThinReactionsAfterANumericalFailure(testCase)
            % the first run (thin reactions free) fails; the repeated run fixes
            % the coupled thin reaction U (5) at 0; R1 (2) loses its range and is
            % fixed as well
            m = tSampling.enzymeUsageModel(1e-7);
            args = {m, 300, 1, 'runParallel', false, 'testInject', {'numerical'}};
            testCase.verifyWarning(@() tSampling.quiet(@() sampleCRHMC(args{:})), 'RAVEN:sampling');
            [sols, sInfo] = tSampling.quiet(@() sampleCRHMC(args{:}));
            testCase.verifyTrue(sInfo.fallback);
            testCase.verifySubstring(sInfo.fallbackReason, 'Injected numerical failure');
            testCase.verifyEqual(sInfo.fixedRxns, [2; 5]);
            testCase.verifyEmpty(sInfo.thinFreeRxns);
            testCase.verifySize(sols, [numel(m.rxns) 300]);
            testCase.verifyEqual(max(sols(5, :)) - min(sols(5, :)), 0);
            testCase.verifyEqual(max(sols(2, :)) - min(sols(2, :)), 0);
            testCase.verifyGreaterThan(max(sols(3, :)) - min(sols(3, :)), 4);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
            testCase.verifyGreaterThanOrEqual(min(sols, [], 2), m.lb - 1e-9);
            testCase.verifyLessThanOrEqual(max(sols, [], 2), m.ub + 1e-9);
        end

        function sampleCRHMCWarnsWithTheNumberOfFixedReactionsInTheFallback(testCase)
            m = tSampling.enzymeUsageModel(1e-7);
            try
                warning('off', 'sample:residual');
                lastwarn('');
                tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, 'testInject', {'numerical'}));
                [msg, id] = lastwarn();
            catch ME
                warning('on', 'sample:residual');
                rethrow(ME);
            end
            warning('on', 'sample:residual');
            testCase.verifyEqual(id, 'RAVEN:sampling');
            testCase.verifySubstring(msg, 'thin reactions');
            testCase.verifySubstring(msg, 'fallback');
            testCase.verifySubstring(msg, 'lose range');
        end

        function sampleCRHMCStopsWithoutTheFallback(testCase)
            m = tSampling.enzymeUsageModel(1e-7);
            testCase.verifyError(@() tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, ...
                'fallback', false, 'testInject', {'numerical'})), 'RAVEN:sampling');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'fallback', 2), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'fallback', 'yes'), 'RAVEN:badInput');
            testCase.verifyError(@() randomSampling(m, 5, 'method', 'crhmc', 'fallback', 2), 'RAVEN:badInput');
        end

        function sampleCRHMCStopsWhenThereIsNothingToFix(testCase)
            % no thin reaction stays free, so the repeated run would be the same
            m = tSampling.parallelModel();
            testCase.verifyError(@() tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, ...
                'testInject', {'numerical'})), 'RAVEN:sampling');
        end

        function sampleCRHMCGivesBothReasonsWhenTheFallbackFailsToo(testCase)
            m = tSampling.enzymeUsageModel(1e-7);
            warning('off', 'RAVEN:sampling');
            testCase.addTeardown(@() warning('on', 'RAVEN:sampling'));
            try
                tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, ...
                    'testInject', {'numerical', 'numerical'}));
                testCase.verifyFail('no error');
            catch ME
                testCase.verifyEqual(ME.identifier, 'RAVEN:sampling');
                testCase.verifySubstring(ME.message, 'First run');
                testCase.verifySubstring(ME.message, 'Second run');
            end
        end

        function sampleCRHMCDoesNotReturnDrawsThatMissTheMassBalances(testCase)
            % the check of the draws against S*v = 0: draws that are off by 1 in
            % one flux must not be returned
            m = tSampling.parallelModel();
            try
                tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, ...
                    'testInject', {'residual'}));
                testCase.verifyFail('no error');
            catch ME
                testCase.verifyEqual(ME.identifier, 'RAVEN:sampling');
                testCase.verifySubstring(ME.message, 'mass balances');
            end
            % with thin reactions free, the repeated run returns draws that pass
            m = tSampling.enzymeUsageModel(1e-7);
            warning('off', 'RAVEN:sampling');
            testCase.addTeardown(@() warning('on', 'RAVEN:sampling'));
            [sols, sInfo] = tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, ...
                'testInject', {'residual'}));
            testCase.verifyTrue(sInfo.fallback);
            testCase.verifySubstring(sInfo.fallbackReason, 'mass balances');
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
            % and it is an error if the repeated draws miss them too
            testCase.verifyError(@() tSampling.quiet(@() sampleCRHMC(m, 100, 1, 'runParallel', false, ...
                'testInject', {'residual', 'residual'})), 'RAVEN:sampling');
        end

        function sampleCRHMCFixesOnlyTheThinReactionsThatAreNotCoupled(testCase)
            % growth-like marginal: R1 couples to the thin reaction U, and the
            % independent thin sink TH is fixed while U stays free
            m = tSampling.enzymeUsageModel(1e-7);
            m.rxns{end+1, 1} = 'TH';
            m.rxnNames = m.rxns;
            m.S(:, end+1) = 0;
            m.S(1, end) = -1;
            m.lb(end+1, 1) = 0;
            m.ub(end+1, 1) = 1e-8;
            m.rev(end+1, 1) = 0;
            m.c(end+1, 1) = 0;
            m.grRules{end+1, 1} = '';
            m.rxnGeneMat(end+1, :) = 0;
            evalc('[sols, sInfo] = sampleCRHMC(m, 600, 2, ''runParallel'', false);');
            testCase.verifyEqual(sInfo.fixedRxns, 6);
            testCase.verifyEqual(sInfo.thinFreeRxns, 5);
            testCase.verifyEqual(max(sols(6, :)) - min(sols(6, :)), 0);
            testCase.verifyLessThan(min(sols(2, :)), 0.5);
            testCase.verifyGreaterThan(max(sols(2, :)), 5.5);
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function sampleCRHMCKeepsManyCoupledThinReactionsFreeAndFixesTheSink(testCase)
            % 30 enzyme usages (each 1e-7 times a wide reaction) and an independent
            % thin sink: more wide reactions than are checked in one batch
            m = tSampling.manyEnzymeUsagesModel(30, 1e-7);
            evalc('[sols, sInfo] = sampleCRHMC(m, 200, 1, ''runParallel'', false, ''maxTime'', 120);');
            testCase.verifyEqual(sInfo.fixedRxns, numel(m.rxns));
            testCase.verifyEqual(sInfo.thinFreeRxns, (33:62)');
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function sampleCRHMCFindsTheSameThinReactionsWithWorkers(testCase)
            testCase.assumeTrue(~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox'), ...
                'needs the Parallel Computing Toolbox');
            m = tSampling.manyEnzymeUsagesModel(30, 1e-7);
            try
                evalc('[~, sInfo] = sampleCRHMC(m, 20, 1, ''runParallel'', true, ''maxStep'', 2);');
            catch err
                testCase.assumeFail(['no parallel pool: ' err.message]);
            end
            testCase.addTeardown(@() delete(gcp('nocreate')));
            testCase.verifyEqual(sInfo.fixedRxns, numel(m.rxns));
            testCase.verifyEqual(sInfo.thinFreeRxns, (33:62)');
        end

        function sampleCRHMCFixesThinReactionsWithAnyPositionOfZero(testCase)
            % a range above zero, below zero and across zero
            cases = {[2, 2 + 1e-8, 1], [-2 - 1e-8, -2, -1], [-4e-7, 3e-7, 1], [-3e-7, 4e-7, 1]};
            for k = 1:numel(cases)
                c = cases{k};
                m = tSampling.thinBoundsModel(c(1), c(2), c(3));
                evalc('[sols, sInfo] = sampleCRHMC(m, 300, 1, ''runParallel'', false);');
                testCase.verifyEqual(sInfo.fixedRxns, 5, sprintf('case %d', k));
                testCase.verifyEmpty(sInfo.thinFreeRxns);
                testCase.verifyEqual(max(sols(5, :)) - min(sols(5, :)), 0);
                testCase.verifyGreaterThanOrEqual(sols(5, 1), c(1));
                testCase.verifyLessThanOrEqual(sols(5, 1), c(2));
                testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
                testCase.verifyLessThan(min(sols(2, :)), 1);
                testCase.verifyGreaterThan(max(sols(2, :)), 4);
            end
        end

        function sampleCRHMCUnseededRunsDiffer(testCase)
            m = tSampling.parallelModel();
            before = rng;
            testCase.addTeardown(@() rng(before));
            rng(2, 'twister');
            state = rng;
            evalc('[s1, i1] = sampleCRHMC(m, 20, [], ''runParallel'', false);');
            evalc('[s2, i2] = sampleCRHMC(m, 20, [], ''runParallel'', false);');
            testCase.verifyEqual(rng, state);
            testCase.verifyNotEqual(s1, s2);
            testCase.verifyNotEqual(i1.seed, i2.seed);
            evalc('[s3, i3] = sampleCRHMC(m, 20, i1.seed, ''runParallel'', false);');
            testCase.verifyEqual(s3, s1);
        end

        function sampleCRHMCChecksEveryArgument(testCase)
            m = tSampling.parallelModel();
            bad = {
                {0}, {-5}, {2.5}, {NaN}, {[1 2]}, {Inf};
                };
            for k = 1:numel(bad)
                testCase.verifyError(@() sampleCRHMC(m, bad{k}{1}, 1), 'RAVEN:badInput');
            end
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'nWorkers', 0), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'nWorkers', -1), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'nWorkers', 1.5), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'nWorkers', NaN), 'RAVEN:badInput');
            for v = {NaN, Inf, 'a', 0, [1 2]}
                testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'threads', v{1}), 'RAVEN:badInput');
            end
            for v = {NaN, 0, -1, 'a'}
                testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'maxTime', v{1}), 'RAVEN:badInput');
            end
            for v = {NaN, 0, 'a', 0.5}
                testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'maxStep', v{1}), 'RAVEN:badInput');
            end
            for v = {Inf, -1, NaN, 'a', [1 2]}
                testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'minFluxWidth', v{1}), 'RAVEN:badInput');
            end
            fb = [m.lb, m.ub];
            fb(2, :) = [4 3];
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'fluxBounds', fb), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'fluxBounds', zeros(3, 2)), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'runParallel', 'yes'), 'RAVEN:badInput');
            testCase.verifyError(@() sampleCRHMC(m, 5, 1, 'runParallel', NaN), 'RAVEN:badInput');
            m2 = m;
            m2.lb(2) = 7;
            testCase.verifyError(@() sampleCRHMC(m2, 5, 1), 'RAVEN:badInput');
        end

        function sampleCRHMCWarnsThatTheRightHandSideIsIgnored(testCase)
            m = tSampling.parallelModel();
            m.b(1) = 1;
            testCase.verifyWarning(@() sampleCRHMC(m, 20, 1, 'runParallel', false), 'RAVEN:sampling');
            evalc('sols = sampleCRHMC(m, 20, 1, ''runParallel'', false);');
            testCase.verifyLessThan(max(abs(m.S * sols), [], 'all'), 1e-6);
        end

        function randomSamplingUnknownMethodErrors(testCase)
            testCase.verifyError( ...
                @() randomSampling(testCase.model, 5, 'method', 'gibbs'), ...
                'RAVEN:badInput');
        end

        function randomSamplingLoopDetectionUsesModelBounds(testCase)
            % Loop detection must take its threshold from the model. R2/R3
            % form an a -> b -> a loop that runs up to this model's 100 cap,
            % while the linear path R1 -> R4 is held to 10. A threshold that
            % assumes ±1000 bounds matches neither, leaving the loop
            % reactions to be sampled as if they were loop-free.
            m = tSampling.loopModel();
            evalc(['[~, goodRxns] = randomSampling(m, 2, ''method'', ' ...
                '''randomObjective'', ''seed'', 1);']);
            testCase.verifyEqual(sort(goodRxns(:))', [1 4]);
        end


        function randomSamplingSeedHoldsForParallelWorkers(testCase)
            % The random objectives are drawn on the workers.
            testCase.assumeTrue(~isempty(ver('parallel')), 'needs the Parallel Computing Toolbox');
            args = {'method','randomObjective','seed',42,'runParallel'};
            evalc('s1 = randomSampling(testCase.model, 6, args{:}, true);');
            evalc('s2 = randomSampling(testCase.model, 6, args{:}, true);');
            testCase.verifyEqual(s1, s2);
        end

        function randomSamplingWithoutParallelStartsNoPool(testCase)
            testCase.assumeTrue(~isempty(ver('parallel')), 'needs the Parallel Computing Toolbox');
            m = tSampling.parallelModel();
            for method = {'achr','chrr'}
                delete(gcp('nocreate'));
                evalc(['randomSampling(m, 3, ''method'', method{1}, ''thinning'', 2, ' ...
                    '''nBurnin'', 2, ''seed'', 1, ''runParallel'', false);']);
                testCase.verifyEmpty(gcp('nocreate'), method{1});
            end
        end

        function randomSamplingRefusesTooManyObjectives(testCase)
            % Only two reactions of the model can be used as objective.
            m = tSampling.loopModel();
            testCase.verifyError(@() randomSampling(m, 2, 'method', 'randomObjective', ...
                'nObjectives', 3, 'runParallel', false), 'RAVEN:badInput');
        end
    end

    methods (Static, Access = private)

        function m = modelFromMatrix(S, lb, ub)
            % A model with the given stoichiometric matrix and bounds, without genes.
            [nMets, nRxns] = size(S);
            m = struct();
            m.id       = 'fromMatrix';
            m.rxns     = arrayfun(@(i) sprintf('R%d', i), (1:nRxns)', 'UniformOutput', false);
            m.rxnNames = m.rxns;
            m.mets     = arrayfun(@(i) sprintf('m%d', i), (1:nMets)', 'UniformOutput', false);
            m.metNames = m.mets;
            m.metComps = ones(nMets, 1);
            m.comps    = {'c'};
            m.compNames= {'cytosol'};
            m.S = sparse(S);
            m.lb  = lb;
            m.ub  = ub;
            m.rev = zeros(nRxns, 1);
            m.c   = zeros(nRxns, 1);
            m.b   = zeros(nMets, 1);
            m.genes = {}; m.grRules = repmat({''}, nRxns, 1); m.rxnGeneMat = sparse(nRxns, 0);
            m.metFormulas = repmat({'C'}, nMets, 1);
        end

        function id = lastWarningId()
            [~, id] = lastwarn;
        end

        function m = nearlyFixedReactionModel()
            % The parallel model plus a reaction without metabolites.
            m = tSampling.parallelModel();
            m.rxns{end+1, 1} = 'NF';
            m.rxnNames = m.rxns;
            m.S(:, end+1) = 0;
            m.lb(end+1, 1) = 0;
            m.ub(end+1, 1) = 10;
            m.rev(end+1, 1) = 0;
            m.c(end+1, 1) = 0;
            m.grRules{end+1, 1} = '';
            m.rxnGeneMat(end+1, :) = 0;
        end

        function varargout = quiet(f)
            % call f and discard what it prints; the outputs of f are returned
            n = max(nargout, 1);
            out = cell(1, n);
            evalc('[out{1:n}] = f();');
            varargout = out;
        end

        function m = enzymeUsageModel(k)
            % The parallel model plus an enzyme usage U = k*R1: R1 makes k units of
            % the metabolite e and U (reaction 5) removes it.
            m = tSampling.parallelModel();
            m.mets{end+1, 1} = 'e';
            m.metNames = m.mets;
            m.metComps(end+1, 1) = 1;
            m.metFormulas{end+1, 1} = 'C';
            m.b(end+1, 1) = 0;
            m.S(3, 2) = k;
            m.rxns{end+1, 1} = 'U';
            m.rxnNames = m.rxns;
            m.S(3, 5) = -1;
            m.lb(5, 1) = 0;
            m.ub(5, 1) = 1000;
            m.rev(5, 1) = 0;
            m.c(5, 1) = 0;
            m.grRules{5, 1} = '';
            m.rxnGeneMat(5, :) = 0;
        end

        function m = manyEnzymeUsagesModel(N, k)
            % Reactions: EX_in (1), R_i (2..N+1, in [0, 6]), EX_out (N+2), U_i = k*R_i
            % (N+3..2N+2, in [0, 6k]) and a thin sink TH of a (2N+3, up to 1e-8).
            % The order of the reactions in the output: EX_in, R_i, EX_out, U_i, TH.
            nR = 2*N + 3;
            S = zeros(N + 2, nR);
            S(1, 1) = 1;                      % a is made by EX_in
            S(1, 2:N+1) = -1;                 % and used by R_i
            S(1, nR) = -1;                    % and by TH
            S(2, 2:N+1) = 1;                  % b is made by R_i
            S(2, N+2) = -1;                   % and used by EX_out
            for i = 1:N
                S(2+i, 1+i) = k;              % e_i is made by R_i
                S(2+i, N+2+i) = -1;           % and used by U_i
            end
            lb = zeros(nR, 1);
            ub = [6*N + 1; 6*ones(N, 1); 1000; 6*k*ones(N, 1); 1e-8];
            m = tSampling.modelFromMatrix(S, lb, ub);
        end

        function m = thinBoundsModel(lb, ub, sgn)
            % The parallel model plus a reaction TH with the given bounds that
            % consumes (sgn = 1) or produces (sgn = -1) the metabolite a.
            m = tSampling.parallelModel();
            m.rxns{end+1, 1} = 'TH';
            m.rxnNames = m.rxns;
            m.S(:, end+1) = [-sgn; 0];
            m.lb(end+1, 1) = lb;
            m.ub(end+1, 1) = ub;
            m.rev(end+1, 1) = 0;
            m.c(end+1, 1) = 0;
            m.grRules{end+1, 1} = '';
            m.rxnGeneMat(end+1, :) = 0;
        end

        function fakeSolverFile(folder)
            % files that look like the solver for the checks of downloadPolytopeSolver
            fid = fopen(fullfile(folder, ['PackedChol0.' mexext]), 'w');
            fclose(fid);
            fid = fopen(fullfile(folder, 'VERSION'), 'w');
            fprintf(fid, 'v1\n');
            fclose(fid);
        end

        function restoreSolverDir(old, d)
            setenv('RAVEN_POLYTOPE_SOLVER_DIR', old);
            if isfolder(d)
                rmdir(d, 's');
            end
        end

        function entry = manifestEntry(node, name)
            % the struct of the manifest with this key (searched in every nested struct)
            entry = [];
            if ~isstruct(node) || ~isscalar(node)
                return
            end
            f = fieldnames(node);
            valid = matlab.lang.makeValidName(name);
            for i = 1:numel(f)
                if strcmp(f{i}, valid)
                    entry = node.(f{i});
                    return
                end
            end
            for i = 1:numel(f)
                entry = tSampling.manifestEntry(node.(f{i}), name);
                if ~isempty(entry)
                    return
                end
            end
        end

        function sha = sha256Of(file)
            md = java.security.MessageDigest.getInstance('SHA-256');
            fid = fopen(file, 'r');
            c = onCleanup(@() fclose(fid));
            while true
                chunk = fread(fid, 2^24, '*uint8');
                if isempty(chunk)
                    break
                end
                md.update(typecast(chunk, 'int8'));
            end
            sha = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
        end

        function m = coupledBlockedModel()
            % EX_in -> a -> W -> 1e-8 c -> T, the same with 2, and three reactions
            % B1..B3 that only produce a metabolite (blocked)
            m = struct();
            m.id       = 'coupled';
            m.rxns     = {'EX_in';'W';'T';'EX_in2';'W2';'T2';'B1';'B2';'B3'};
            m.rxnNames = m.rxns;
            m.mets     = {'a';'c';'a2';'c2';'m1';'m2';'m3'};
            m.metNames = m.mets;
            m.metComps = ones(7, 1);
            m.comps    = {'c'};
            m.compNames= {'cytosol'};
            S = zeros(7, 9);
            S(1, 1) = 1;  S(1, 2) = -1;  S(2, 2) = 1e-8;  S(2, 3) = -1;
            S(3, 4) = 1;  S(3, 5) = -1;  S(4, 5) = 1e-8;  S(4, 6) = -1;
            S(5, 7) = 1;  S(6, 8) = 1;   S(7, 9) = 1;
            m.S = sparse(S);
            m.lb  = zeros(9, 1);
            m.ub  = 10*ones(9, 1);
            m.rev = zeros(9, 1);
            m.c   = zeros(9, 1);
            m.b   = zeros(7, 1);
            m.genes = {}; m.grRules = repmat({''}, 9, 1); m.rxnGeneMat = sparse(9, 0);
            m.metFormulas = repmat({'C'}, 7, 1);
        end

        function m = thinReactionModel(range)
            % The parallel model plus a sink TH of a that carries at most range.
            m = tSampling.parallelModel();
            m.rxns{end+1, 1} = 'TH';
            m.rxnNames = m.rxns;
            m.S(:, end+1) = [-1; 0];
            m.lb(end+1, 1) = 0;
            m.ub(end+1, 1) = range;
            m.rev(end+1, 1) = 0;
            m.c(end+1, 1) = 0;
            m.grRules{end+1, 1} = '';
            m.rxnGeneMat(end+1, :) = 0;
        end

        function m = parallelModel()
            m = struct();
            m.id       = 'parallel';
            m.rxns     = {'EX_in';'R1';'R2';'EX_out'};
            m.rxnNames = m.rxns;
            m.mets     = {'a';'b'};
            m.metNames = {'a';'b'};
            m.metComps = [1;1];
            m.comps    = {'c'};
            m.compNames= {'cytosol'};
            %             EX_in  R1  R2  EX_out
            m.S = sparse([ 1    -1  -1   0;    % a
                           0     1   1  -1]);  % b
            m.lb  = [0;0;0;0];
            m.ub  = [10;6;6;1000];
            m.rev = [0;0;0;0];
            m.c   = [0;0;0;0];
            m.b   = zeros(2,1);
            m.genes = {}; m.grRules = {'';'';'';''}; m.rxnGeneMat = sparse(4,0);
            m.metFormulas = {'C';'C'};
        end

        function m = fixedReactionModel()
            % EX_in -> a -> R1 -> b -> EX_out, a -> R2 -> c -> FIX, with FIX
            % fixed at 700. R2 is forced to 700 through c, so R2 and FIX do
            % not move, and the null-space basis carries rounding noise on them.
            m = struct();
            m.id       = 'fixedReaction';
            m.rxns     = {'EX_in';'R1';'R2';'EX_out';'FIX'};
            m.rxnNames = m.rxns;
            m.mets     = {'a';'b';'c'};
            m.metNames = m.mets;
            m.metComps = [1;1;1];
            m.comps    = {'c'};
            m.compNames= {'cytosol'};
            %             EX_in  R1  R2  EX_out  FIX
            m.S = sparse([ 1    -1  -1   0       0;    % a
                           0     1   0  -1       0;    % b
                           0     0   1   0      -1]);  % c
            m.lb  = [0;0;0;0;700];
            m.ub  = [1000;1000;1000;1000;700];
            m.rev = zeros(5, 1);
            m.c   = zeros(5, 1);
            m.b   = zeros(3, 1);
            m.genes = {}; m.grRules = repmat({''}, 5, 1); m.rxnGeneMat = sparse(5, 0);
            m.metFormulas = repmat({'C'}, 3, 1);
        end

        function m = loopModel()
            m = struct();
            m.id       = 'loop';
            m.rxns     = {'R1';'R2';'R3';'R4'};
            m.rxnNames = m.rxns;
            m.mets     = {'a';'b'};
            m.metNames = {'a';'b'};
            m.metComps = [1;1];
            m.comps    = {'c'};
            m.compNames= {'cytosol'};
            %             R1  R2  R3  R4
            m.S = sparse([ 1  -1   1   0;    % a
                           0   1  -1  -1]);  % b
            m.lb  = [0;0;0;0];
            m.ub  = [10;100;100;100];
            m.rev = [0;0;0;0];
            m.c   = [0;0;0;1];
            m.b   = zeros(2,1);
            m.genes = {}; m.grRules = {'';'';'';''}; m.rxnGeneMat = sparse(4,0);
            m.metFormulas = {'C';'C'};
        end

    end
end
