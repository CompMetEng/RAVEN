function [solutions, info] = sampleCRHMC(model, varargin)
% sampleCRHMC  Constrained Riemannian Hamiltonian Monte Carlo flux sampling.
%
% Draws near-uniform flux vectors from the flux polytope
% {v : S*v = 0, lb <= v <= ub}, using Constrained Riemannian Hamiltonian
% Monte Carlo (Kook, Lee, Shen and Vempala 2022, NeurIPS, arXiv:2202.01908)
% as implemented in the MATLAB package PolytopeSampler (Chen et al. 2023,
% https://github.com/ConstrainedSampler/PolytopeSamplerMatlab, GPL-3.0),
% which is included in src/external/PolytopeSampler with the changes listed in
% its README. The chain moves in the subspace S*v = 0 with the Hessian of the
% logarithmic barrier of the bounds as Riemannian metric, so the step shrinks
% near a bound and stretches along the long directions of the polytope. The
% package removes reactions that are fixed by the stoichiometry and the bounds
% with an interior-point method, tunes the step size and the regularisation
% while it samples, and stops when the effective sample size reaches nSamples,
% so the returned columns are close to independent. The method needs neither
% rounding nor a nullspace basis and works with the sparse stoichiometric
% matrix, which makes it suited to large and ill-conditioned polytopes such as
% enzyme-constrained models.
%
% Constraints to condition on (for example a biomass lower bound or measured
% exchange fluxes) are set on the model before the call.
%
% Reactions whose flux range is below minFluxWidth (default 1e-6) are fixed
% before sampling, unless fixing them takes range away from a reaction that is
% wider than minFluxWidth. A reaction with a range of almost zero slows the
% sampler down when it is sampled exactly. On yeast-GEM, 17 reactions have a
% range between 1e-9 and 1e-6 and are coupled to 170 wider reactions (growth
% among them, with a range of 0.08) through coefficients of about 1e-6. 300
% steps of the sampler took 13 to 19 s with them free and 3 s with them fixed,
% but fixing them fixed the 170 wider reactions as well (growth was then
% sampled as 0).
% A reaction that is blocked (range below 1e-9) is fixed at once. A
% reaction with a small range above that is fixed to the end of its range
% nearest to zero only after a second flux variability analysis of the wider
% reactions shows that none of them loses range. A reaction that is coupled to
% a wider one (for example an enzyme usage that is 1e-7 times the flux through
% its reaction) stays free and is sampled exactly (info.thinFreeRxns). The
% ranges come from flux variability analysis, which takes two LPs per
% reaction; pass fluxBounds from an earlier run (info.fluxBounds) to skip the
% first analysis (the second one still runs when such reactions exist).
%
% Parameters
% ----------
% model : struct
%     a model structure. Every reaction must have a finite range, either from
%     its own bounds or implied by the other constraints.
%
% Name-Value Arguments
% --------------------
% nSamples : double
%     number of flux vectors to return, a positive integer (default 1000). The
%     sampler runs until the estimated effective sample sizes of all chains
%     (lanes and workers) together exceed this number (each chain then holds
%     about nSamples divided by the number of chains effective draws). The
%     draws that it keeps can be a few percent fewer than nSamples
%     (info.nSamplesDrawn), in which case all of them are returned; if there
%     are more, exactly nSamples columns are returned, and the number of
%     draws of the chains (info.nReturned) differs by at most one: a chain
%     with fewer draws returns all of them and the other chains share the
%     rest. If nSamples is below the number of chains, only some chains
%     contribute. The draws of a chain are evenly spaced over its length, in
%     draw order, and the columns of one chain are consecutive.
% seed : double
%     random seed for reproducibility, a non-negative integer below 2^32
%     (default: a new seed from the clock and the process, so that runs
%     differ also between MATLAB sessions; it is returned in info.seed). The
%     global random stream of the caller is neither used nor changed. The chains
%     of several workers use independent random streams of this seed. The same
%     seed gives the same samples only with the same solver files (see the
%     README of the package).
% maxTime : double
%     longest run time of the sampler in seconds (default 28800, 8 hours). If the
%     effective sample size has not reached nSamples by then, the samples drawn
%     so far are returned with a warning. On ecYeastGEM and Human-GEM, runs of
%     4 hours on up to 3 cores agreed with each other.
% nWorkers : double
%     number of parallel chains of the sampler (default 1). The returned
%     samples come from all chains. Requires the MATLAB Parallel Computing
%     Toolbox.
% minFluxWidth : double
%     reactions whose flux range (from flux variability analysis) is below
%     this value are fixed before sampling if that takes no range away from a
%     wider reaction (see above); a finite non-negative number (default 1e-6).
%     0 samples the exact polytope, which can be slower when some reactions
%     have a very small range.
% fluxBounds : double
%     nRxns-by-2 matrix of the minimal and maximal flux of every reaction (as
%     returned by getAllowedBounds, or in info.fluxBounds of an earlier call
%     with the same constraints; no lower value above its upper value).
%     Default: calculated with getAllowedBounds when minFluxWidth is above 0,
%     without the linear program of an end that an earlier solution already
%     has at the model bound (option verifyEnds of getAllowedBounds); the ends
%     then differ from the solver's optimum by at most 1e-9.
% solverThreshold : double
%     the sampler recomputes a lane of its linear algebra in double-double
%     precision when the accuracy estimate of the double precision result is
%     above this value (default 1e-1). A larger value is faster and less
%     accurate. On Human-GEM, 1e-1 lets 28% of the lanes use the double
%     precision result instead of 4% at 1e-2; the log-density error over all
%     lanes is about 0.04 (standard deviation) and the acceptance rate does
%     not change. On ecYeastGEM the accuracy estimates of all lanes are above
%     both values, so every lane is recomputed in double-double precision at
%     1e-2 and at 1e-1, and the value changes nothing. Use 1e-2 for the most
%     accurate steps.
% solverBuild : char
%     which compiled solver to use: 'auto' (default), 'openmp' or 'serial'.
%     'openmp' runs the double-double lanes in parallel threads and is
%     available for Linux. 'serial' is available on every platform. 'auto'
%     takes 'openmp' where it is available and loads, and 'serial' otherwise
%     (with a warning, RAVEN:sampling, if the OpenMP files do not load, for
%     example without libgomp.so.1). An explicit 'openmp' stops with an error
%     in that case. Both give
%     the same numbers bit by bit. The files come from the toolbox-assets
%     repository (see downloadPolytopeSolver).
% threads : double
%     number of threads of the 'openmp' solver build (at most 4, the number of
%     lanes of the solver). Default: maxNumCompThreads for one worker and 1
%     for several workers. Ignored by the 'serial' build.
% maxStep : double
%     largest number of steps of the sampler (default Inf), for runs of fixed
%     length.
% runParallel : logical
%     run the flux variability analysis of minFluxWidth in parallel (default
%     true; requires the MATLAB Parallel Computing Toolbox, without it the
%     analysis runs serially).
% fallback : logical
%     if the exact treatment of thin reactions that are coupled to wider ones
%     (they stay free, see above) makes the problem numerically unsamplable,
%     redo the run with these reactions fixed (default true). The condition is
%     the error of the sampler that the flux ranges are too small or too
%     different for the solver (Polytope:Numerical), or draws that miss the
%     mass balances by more than 1e-4 of the size of the terms. The reactions
%     are then fixed to the end of their range nearest to zero in one feasible
%     flux distribution, as for minFluxWidth above; the reactions that they
%     leave with a range below minFluxWidth (a flux variability analysis of the
%     model with them fixed) are fixed at the same flux distribution. The run
%     is repeated (with the same maxTime), the draws are checked again, and a
%     warning with the identifier RAVEN:sampling names the number of fixed
%     reactions. The
%     reactions that are coupled to them can lose range in this run (the
%     draws are skewed), and info.fallback is true. With false, the function
%     stops with an error after the first failure, so that only the exact
%     treatment is used. If the repeated run fails as well, the function
%     stops with an error that gives both reasons.
%
% Returns
% -------
% solutions : double
%     nRxns-by-nSamples matrix of flux vectors.
% info : struct
%     nSamplesDrawn (columns drawn before the selection of nSamples), prepareTime,
%     sampleTime (summed over the workers) and fvaTime in seconds,
%     nDimensions (the number of free variables after the removal of fixed
%     reactions, not the dimension of the polytope: it ignores the equality
%     constraints that remain), dimension (nDimensions minus the rank of the
%     remaining equality constraints, the dimension of the polytope that is
%     sampled; this assumes that the remaining equality constraints have full
%     rank), rhat (split R-hat of every reaction over the chains, each
%     chain cut in two halves; below 1.01 means the chains agree; it uses all
%     drawn columns, also those that are not returned), rhatMax (its
%     maximum), ess (smallest effective sample size over the free reactions,
%     for each chain, calculated from the returned draws when fewer than
%     the drawn ones are returned), nDraws (draws of each chain, after thinning by the sampler and
%     before the selection of nSamples), nReturned (draws of each chain in
%     solutions), terminate (1 if the effective sample size was
%     reached, 2 for maxTime, maxStep or the memory limit, 3 if the step size
%     became too small, negative if another worker stopped) and
%     terminateReason ('samples', 'maxTime', 'maxStep', 'memory', 'stepSize' or
%     'other worker') of each chain, fixedRxns (indices of the reactions
%     fixed because of minFluxWidth), thinFreeRxns (reactions with a range
%     below minFluxWidth that stay free because they are coupled to a wider
%     reaction), fluxBounds (the flux ranges used, empty if minFluxWidth is 0
%     and none were given), seed (the seed of the sampler), solverBuild
%     ('openmp' or 'serial') and threads (threads used by the solver),
%     fallback (true if the run was repeated with the thin reactions fixed, see
%     the option fallback) and fallbackReason (why the first run failed, empty
%     if there was no fallback). With a fallback, fixedRxns and thinFreeRxns
%     describe the repeated run (no reaction stays free as a thin one).
%
% Notes
% -----
% The PolytopeSampler code is on the MATLAB path only while this function
% runs. The sampler needs its compiled mex solver (a sparse Cholesky
% factorisation); there is no MATLAB version of it. The files are downloaded
% on first use (downloadPolytopeSolver). If there is no bundle for the platform
% (Linux on ARM) or it cannot be downloaded, the function stops
% with an error that names the cause. Point the environment variable
% RAVEN_POLYTOPE_SOLVER_DIR to a folder with the bundle to use files that you
% have. The bundles are built from the C++ source in the toolbox-assets
% repository (third_party/PolytopeSamplerMatlab and polytope-solver); RAVEN
% holds no C++ source of the solver.
%
% The sampler warns if it stopped before nSamples effective samples were
% reached, if the samples violate a constraint, or if a variable is unbounded
% (sample:terminate, sample:residual and Polytope:Unbounded). It errors if
% the model has no feasible flux distribution, and if the flux ranges are so
% small or so different that the solver cannot keep the mass balances even
% after the fallback (the draws are not returned then). It warns (with the
% identifier RAVEN:sampling) if it had to fix thin reactions that are coupled
% to wider ones to get draws.
%
% Recommended run configuration, from timings on yeast-GEM and an enzyme
% constrained yeast model. A chain is serial in its main loop; the solver
% threads speed up only the double-double part. For many chains, run
% independent chains with one core each (for example one MATLAB process or job
% per chain with 'threads', 1, or 'nWorkers' with one core per worker) and
% combine the draws; this gives the most effective samples per core-second. To
% get one long chain on a large model (several thousand reactions) quickly,
% use the 'openmp' build with up to 4 threads on 4 cores. Do not ask for more
% threads or workers than cores: oversubscribed cores slow every chain down.
% Check info.rhatMax (below 1.01) and info.terminateReason ('samples').
%
% Examples
% --------
%     solutions = sampleCRHMC(model, 1000, 1);
%     solutions = randomSampling(model, 1000, 'method', 'crhmc', 'seed', 1);
%     % exact polytope, reuse of flux ranges
%     [~, info] = sampleCRHMC(model, 500, 1, 'minFluxWidth', 0);
%     solutions = sampleCRHMC(model, 500, 2, 'fluxBounds', info.fluxBounds);
%
% See also
% --------
% randomSampling, sampleCHRR, sampleACHR, getAllowedBounds, downloadPolytopeSolver

p = parseRAVENargs(varargin, {'nSamples',1000; 'seed',[]; 'maxTime',28800; 'nWorkers',1; ...
    'minFluxWidth',1e-6; 'fluxBounds',[]; 'solverThreshold',1e-1; 'solverBuild','auto'; ...
    'threads',[]; 'maxStep',Inf; 'runParallel',true; 'fallback',true; 'testInject',{}});
nSamples = p.nSamples;
seed = p.seed;
maxTime = p.maxTime;
nWorkers = p.nWorkers;
if isempty(nSamples); nSamples = 1000; end
if isempty(maxTime); maxTime = 28800; end
if isempty(nWorkers); nWorkers = 1; end
if ~isRealScalar(nSamples) || ~isfinite(nSamples) || nSamples < 1 || nSamples ~= floor(nSamples)
    error('RAVEN:badInput', 'sampleCRHMC: nSamples must be a positive integer.');
end
if ~isempty(seed) && ~(isRealScalar(seed) && seed >= 0 && seed == floor(seed) && seed < 2^32)
    error('RAVEN:badInput', 'sampleCRHMC: the seed must be a non-negative integer below 2^32.');
end
if ~isRealScalar(maxTime) || ~(maxTime > 0)
    error('RAVEN:badInput', 'sampleCRHMC: maxTime must be a positive number of seconds.');
end
if ~isRealScalar(nWorkers) || ~(nWorkers >= 1) || (nWorkers ~= floor(nWorkers))
    error('RAVEN:badInput', 'sampleCRHMC: nWorkers must be a positive integer.');
end
if ~isRealScalar(p.maxStep) || ~(p.maxStep >= 1)
    error('RAVEN:badInput', 'sampleCRHMC: maxStep must be a number of at least 1 (Inf for no limit).');
end
if ~isempty(p.threads) && (~isRealScalar(p.threads) || ~isfinite(p.threads) || p.threads < 1)
    error('RAVEN:badInput', 'sampleCRHMC: threads must be a finite number of at least 1.');
end
if ~isRealScalar(p.minFluxWidth) || ~isfinite(p.minFluxWidth) || p.minFluxWidth < 0
    error('RAVEN:badInput', 'sampleCRHMC: minFluxWidth must be a finite non-negative number.');
end
if ~isRealScalar(p.solverThreshold) || ~(p.solverThreshold >= 0)
    error('RAVEN:badInput', 'sampleCRHMC: solverThreshold must be a non-negative number.');
end
if ~((islogical(p.runParallel) || isnumeric(p.runParallel)) && isscalar(p.runParallel) && ismember(p.runParallel, [0 1]))
    error('RAVEN:badInput', 'sampleCRHMC: runParallel must be true or false.');
end
if ~(ischar(p.solverBuild) || (isstring(p.solverBuild) && isscalar(p.solverBuild))) || ...
        ~ismember(char(p.solverBuild), {'auto', 'openmp', 'serial'})
    error('RAVEN:badInput', 'sampleCRHMC: solverBuild must be ''auto'', ''openmp'' or ''serial''.');
end
solverBuild = char(p.solverBuild);
if ~((islogical(p.fallback) || isnumeric(p.fallback)) && isscalar(p.fallback) && ismember(p.fallback, [0 1]))
    error('RAVEN:badInput', 'sampleCRHMC: fallback must be true or false.');
end
useFallback = logical(p.fallback);
inject = p.testInject; % for the tests: failure to inject into the attempts, e.g. {'numerical', ''}
if ischar(inject)
    inject = {inject};
end

nRxns = numel(model.rxns);
if any(model.lb > model.ub)
    error('RAVEN:badInput', 'sampleCRHMC: some reactions have a lower bound above the upper bound.');
end
if any(~isfinite(model.lb) | ~isfinite(model.ub))
    error('RAVEN:sampling', ['sampleCRHMC: every reaction needs finite lower and upper bounds. ' ...
        'Set the unbounded reactions to the largest flux that is possible.']);
end
fluxBounds = p.fluxBounds;
if ~isempty(fluxBounds)
    if ~isnumeric(fluxBounds) || ~isequal(size(fluxBounds), [nRxns 2]) || any(~isfinite(fluxBounds(:)))
        error('RAVEN:badInput', 'sampleCRHMC: fluxBounds must be a finite nRxns-by-2 matrix.');
    end
    if any(fluxBounds(:, 1) > fluxBounds(:, 2))
        error('RAVEN:badInput', 'sampleCRHMC: fluxBounds has reactions with a minimal flux above the maximal flux.');
    end
end

% the sampler works with S*v = 0; a right-hand side of the mass balances is not used
lpModel = model;
if isfield(model, 'b') && any(model.b(:) ~= 0)
    warning('RAVEN:sampling', 'sampleCRHMC: model.b is not zero. The sampler uses S*v = 0 and ignores model.b.');
end
lpModel.b = zeros(size(model.S, 1), 1);
lpModel.c = zeros(nRxns, 1);

% a feasible flux distribution; the sampler would fail without a clear message
sol = solveLP(lpModel);
if isempty(sol.f) || isempty(sol.x) || sol.stat < 0
    error('RAVEN:sampling', 'sampleCRHMC: the model has no feasible flux distribution with its bounds.');
end

% fix the reactions with a range below minFluxWidth
lb = model.lb(:);
ub = model.ub(:);
fixedRxns = zeros(0, 1);
thinFreeRxns = zeros(0, 1);
fvaTime = 0;
if p.minFluxWidth > 0
    if isempty(fluxBounds)
        t = tic;
        [minFlux, maxFlux] = getAllowedBounds(lpModel, 'runParallel', p.runParallel, 'verifyEnds', true);
        fvaTime = toc(t);
        % solver noise can give a maximum just below the minimum: the ranges
        % are returned in info.fluxBounds and accepted again as fluxBounds
        fluxBounds = [minFlux(:), max(maxFlux(:), minFlux(:))];
        if any(~isfinite(fluxBounds(:)))
            error('RAVEN:sampling', 'sampleCRHMC: the flux ranges of some reactions could not be calculated.');
        end
    end
    [lb, ub, fixedRxns, thinFreeRxns] = fixThinReactions(lpModel, fluxBounds, p.minFluxWidth, p.runParallel);
end

% Polytope code lives in a folder that genpath skips, so that its generic
% function names (sample, integrate, ...) do not enter the user's path.
root = fullfile(findRAVENroot(), 'src', 'external', 'PolytopeSampler', 'resources');
binRoot = fullfile(root, 'bin');
[binDir, build, noSolverReason] = selectSolver(solverBuild);
oldPath = path;
restorePath = onCleanup(@() path(oldPath));
addpath(genpath(fullfile(root, 'code')));
if isfolder(binRoot)
    addpath(binRoot);
end
if ~isempty(binDir)
    addpath(binDir);
end
if strcmp(solverBuild, 'auto') && strcmp(build, 'openmp')
    % the OpenMP files may not load (for example without libgomp.so.1): use the serial build then
    [loadable, cause] = solverLoads();
    if ~loadable
        warning('RAVEN:sampling', ['sampleCRHMC: the OpenMP build of the solver cannot be loaded (%s); ' ...
            'the serial build is used.'], cause);
        path(oldPath);
        addpath(genpath(fullfile(root, 'code')));
        if isfolder(binRoot)
            addpath(binRoot);
        end
        [binDir, build, noSolverReason] = selectSolver('serial');   % clears the loaded names
        if ~isempty(binDir)
            addpath(binDir);
        end
    end
end
checkSolver(binDir, noSolverReason, build);

threads = p.threads;
if isempty(threads)
    if nWorkers == 1
        threads = maxNumCompThreads;
    else
        threads = 1;
    end
end
threads = max(1, min(4, floor(threads)));
if ~strcmp(build, 'openmp')
    threads = 1;
end
if nWorkers > 1 && threads > 1
    warning('RAVEN:sampling', ['sampleCRHMC: every one of the %d workers opens %d solver threads. ' ...
        'Keep nWorkers*threads at or below the number of cores.'], nWorkers, threads);
end

problem = struct('Aeq', sparse(model.S), 'beq', zeros(size(model.S, 1), 1), ...
    'lb', lb, 'ub', ub);
opts = default_options();
opts.seed = seed;
opts.maxTime = maxTime;
opts.maxStep = p.maxStep;
opts.nWorkers = nWorkers;
opts.solverThreshold = p.solverThreshold;
opts.threads = threads;
if nWorkers ~= 1 && isempty(ver('parallel'))
    warning('RAVEN:sampling', ['sampleCRHMC: the Parallel Computing Toolbox is not available, ' ...
        'so the sampler runs one chain instead of %d.'], nWorkers);
end

fallback = false;
fallbackReason = '';
[out, reason] = attemptSample(model, problem, nSamples, opts, thinFreeRxns, getInject(inject, 1));
if ~isempty(reason)
    if ~useFallback || isempty(thinFreeRxns)
        if ~useFallback && ~isempty(thinFreeRxns)
            reason = [reason ' The fallback that fixes the thin reactions is switched off.'];
        end
        error('RAVEN:sampling', 'sampleCRHMC: %s', reason);
    end
    % the old rule: fix the thin reactions at the end of their range nearest to
    % zero in one feasible flux distribution, and sample again
    fallback = true;
    fallbackReason = reason;
    nFree = numel(thinFreeRxns);
    fixedRxns = sort([fixedRxns; thinFreeRxns]);
    thinFreeRxns = zeros(0, 1);
    [lbF, ubF, vertex] = pinAtVertex(lpModel, fluxBounds, fixedRxns);
    % the reactions that are coupled to the fixed ones lose range: those that
    % are left with a range below minFluxWidth are fixed at the same flux
    % distribution (which satisfies all the fixed values), as long as there are any
    for iter = 1:10
        m2 = lpModel;
        m2.lb = lbF;
        m2.ub = ubF;
        t = tic;
        [mn, mx] = getAllowedBounds(m2, 'runParallel', p.runParallel, 'verifyEnds', true);
        fvaTime = fvaTime + toc(t);
        more = find((mx(:) - mn(:) < p.minFluxWidth) & (ubF > lbF));
        if isempty(more)
            break
        end
        lbF(more) = min(max(vertex(more), lbF(more)), ubF(more));
        ubF(more) = lbF(more);
        fixedRxns = sort([fixedRxns; more]);
    end
    problem.lb = lbF;
    problem.ub = ubF;
    warning('RAVEN:sampling', ['sampleCRHMC: sampling with %d thin reactions that are coupled to wider reactions left free failed: %s ' ...
        'The run is repeated with %d reactions fixed in total (the thin ones, and the reactions that they leave with a range below minFluxWidth), ' ...
        'each at the end of its range nearest to zero in one feasible flux distribution. ' ...
        'Reactions that are coupled to them can lose range, so the draws are skewed. ' ...
        'Use ''fallback'', false to keep the exact treatment and stop with an error instead.'], nFree, reason, numel(fixedRxns));
    [out, reason2] = attemptSample(model, problem, nSamples, opts, thinFreeRxns, getInject(inject, 2));
    if ~isempty(reason2)
        error('RAVEN:sampling', ['sampleCRHMC: sampling failed with the thin reactions free and after fixing them. ' ...
            'First run: %s Second run, with %d reactions fixed: %s'], reason, numel(fixedRxns), reason2);
    end
end

drawn = size(out.samples, 2);
reasons = cellstr(out.terminateReason);
nDraws = out.nDraws(:)';
% The columns of out.samples come chain by chain (lane by lane and worker by
% worker). When more than nSamples were drawn, the chains contribute the same
% number of draws, up to one (spread evenly over its length, in draw order)
% so that no chain is cut off; see selectCRHMCDraws.
cols = selectCRHMCDraws(nDraws, nSamples);
solutions = out.samples(:, cols);
edges = [0, cumsum(nDraws)];
nReturned = zeros(1, numel(nDraws));
for c = 1:numel(nDraws)
    nReturned(c) = nnz(cols > edges(c) & cols <= edges(c+1));
end

info = struct();
info.nSamplesDrawn = drawn;
info.prepareTime = out.prepareTime;
info.sampleTime = out.sampleTime;
info.fvaTime = fvaTime;
info.nDimensions = size(out.problem.T, 2);
info.dimension = size(out.problem.T, 2) - size(out.problem.A, 1);
if isfield(out, 'summary')
    info.rhat = out.summary.r_hat(:);
else
    info.rhat = ones(nRxns, 1);
end
info.rhatMax = max(info.rhat);
if isfield(out, 'ess')
    info.ess = out.ess;
else
    info.ess = [];
end
if ~isempty(info.ess) && numel(cols) < drawn
    info.ess = returnedESS(out.problem.T, solutions, nReturned);
end
info.nDraws = out.nDraws;
info.nReturned = nReturned;
info.terminate = out.terminate;
info.terminateReason = reasons(:)';
info.fixedRxns = fixedRxns;
info.thinFreeRxns = thinFreeRxns;
info.fallback = fallback;
info.fallbackReason = fallbackReason;
if isfield(out, 'opts') && isfield(out.opts, 'seed')
    info.seed = out.opts.seed;
else
    info.seed = seed;
end
info.fluxBounds = fluxBounds;
info.solverBuild = build;
info.threads = threads;
end

function mode = getInject(inject, k)
% the failure to inject into attempt k (tests only), '' for none
mode = '';
if numel(inject) >= k
    mode = inject{k};
end
end

function [out, reason] = attemptSample(model, problem, nSamples, opts, thinFreeRxns, inject)
% Run the sampler and check the draws against S*v = 0. reason is empty if
% there are draws, otherwise it says why there are none (a numerical failure
% of the sampler or draws that miss the mass balances). Other errors of the
% sampler are raised.
out = [];
reason = '';
try
    if strcmp(inject, 'numerical')
        error('Polytope:Numerical', 'Injected numerical failure.');
    end
    out = sample(problem, nSamples, opts);
catch err
    if ~strcmp(err.identifier, 'Polytope:Numerical')
        error('RAVEN:sampling', 'sampleCRHMC: the sampler failed: %s', err.message);
    end
    msg = [err.message ' The flux ranges of the model are extremely small or very different between reactions' ...
        ' (for example a reaction that is forced to carry a flux at the edge of what the others allow).'];
    if ~isempty(thinFreeRxns)
        msg = [msg sprintf(' %d reactions with a range below minFluxWidth stay free, because fixing them would take range from wider reactions.', ...
            numel(thinFreeRxns))];
    end
    reason = ['the sampler failed: ' msg];
    return
end
if strcmp(inject, 'residual')
    out.samples(1, :) = out.samples(1, :) + 1;
end
% samples that miss the mass balances are not returned
resid = 0;
for first = 1:1000:size(out.samples, 2)
    B = out.samples(:, first:min(first+999, end));
    resid = max(resid, max(abs(model.S*B) ./ (1 + abs(model.S)*abs(B)), [], 'all'));
end
if resid > 1e-4
    reason = sprintf(['the draws miss the mass balances (largest residual %.1e relative to the size of the terms). ' ...
        'The solver cannot keep the constraints for this model; the flux ranges are probably extremely small or very different between reactions.'], resid);
    out = [];
end
end

function ess = returnedESS(T, solutions, nReturned)
% Smallest effective sample size over the free variables for each chain of the
% returned draws (one row of the flux vectors for every free variable).
[row, col] = find(T);
[~, first] = unique(col, 'first');
rows = row(first);
if isempty(rows)
    ess = nReturned; % no free variables: nothing to estimate
    return
end
edges = [0, cumsum(nReturned)];
ess = zeros(1, numel(nReturned));
for c = 1:numel(nReturned)
    n = nReturned(c);
    if n < 4
        ess(c) = n;
    else
        ess(c) = min(effective_sample_size(solutions(rows, edges(c)+1:edges(c+1))));
    end
end
end

function tf = isRealScalar(x)
tf = isnumeric(x) && isscalar(x) && isreal(x);
end

function [binDir, build, reason] = selectSolver(solverBuild)
% The folder with the mex files of the requested build, and the build. An
% empty folder means that there are no downloaded or given files; reason says
% why (files in resources/bin can still be used).
persistent lastDir
binDir = '';
reason = '';
build = 'serial';
switch solverBuild
    case 'openmp'
        [binDir, reason] = downloadPolytopeSolver('openmp');
        if isempty(binDir)
            error('RAVEN:sampling', ['sampleCRHMC: the OpenMP build of the solver is not available: %s. ' ...
                'Use ''solverBuild'', ''serial'' or ''auto''.'], reason);
        end
        build = 'openmp';
    case 'auto'
        if isunix && ~ismac
            binDir = downloadPolytopeSolver('openmp', true);
        end
        if ~isempty(binDir)
            build = 'openmp';
        else
            [binDir, reason] = downloadPolytopeSolver('serial');
        end
    case 'serial'
        [binDir, reason] = downloadPolytopeSolver('serial');
end
% a mex file that is loaded stays in use until it is cleared, also when the path changes
if ~strcmp(lastDir, binDir)
    clearSolverNames();
    lastDir = binDir;
end
end

function checkSolver(binDir, reason, build)
% Stop with a message that names the cause if the compiled solver is missing
% or cannot be loaded (the sampler would otherwise fail with an error about a
% missing function). The code of the sampler is on the path here.
found = ~isempty(binDir);
if ~found
    for name = {'PackedChol0', 'PackedChol0SSE', 'PackedChol0native', 'PackedChol0arm'}
        found = found || exist(name{1}, 'file') == 3;
    end
end
if ~found
    reason = regexprep(reason, '[.\s]+$', '');
    if isempty(reason)
        reason = 'no solver files were found';
    end
    error('RAVEN:sampling', ['sampleCRHMC: the compiled solver of the PolytopeSampler is not available: %s. ' ...
        'Set the environment variable RAVEN_POLYTOPE_SOLVER_DIR to a folder with the bundle for this platform, ' ...
        '(the bundles are built from the source in the toolbox-assets repository, see the help of sampleCRHMC).'], reason);
end
[loadable, cause] = solverLoads();
if ~loadable
    where = binDir;
    if isempty(where)
        where = 'src/external/PolytopeSampler/resources/bin';
    end
    hint = '';
    if strcmp(build, 'openmp')
        hint = ' Use ''solverBuild'', ''serial'' or ''auto'' (which falls back to the serial build).';
    end
    error('RAVEN:sampling', ['sampleCRHMC: the compiled solver of the PolytopeSampler in %s cannot be loaded: %s. ' ...
        'The files need a matching platform and, on Linux, glibc 2.25 or newer (the OpenMP build also needs libgomp.so.1).%s'], ...
        where, cause, hint);
end
end

function [ok, cause] = solverLoads()
% true if the solver files on the path load and run a small problem
ok = true;
cause = '';
try
    solver = str2func(MexSolver.solverName(0));
    uid = solver('init', uint64(1), speye(3));
    solver('delete', uid);
catch ME
    ok = false;
    cause = strrep(ME.message, newline, ' ');
end
end

function clearSolverNames()
% a mex file that is loaded stays in use until it is cleared
names = {'cpuInfo'};
for k = [0 1 4]
    for suffix = {'', 'SSE', 'arm', 'native'}
        names{end+1} = sprintf('PackedChol%d%s', k, suffix{1}); %#ok<AGROW>
    end
end
clear(names{:});
end

function [lb, ub, fixedRxns, thinFree] = fixThinReactions(model, fb, minFluxWidth, runParallel)
% Fix the reactions whose flux range is below minFluxWidth, as far as that takes
% no range away from a reaction that is wider.
%
% A reaction with a range below 1e-9 is blocked and is fixed. A reaction with a
% range between that and minFluxWidth is fixed to the end of its range nearest to
% zero (one feasible flux distribution gives consistent values), but only if a
% flux variability analysis of the wider reactions with it fixed shows that none
% of them loses range; a reaction that is coupled to a wider one through a small
% stoichiometric ratio would take its range with it. The analysis stops at the
% first batch of wider reactions in which one loses range (the narrowest ones and
% the suspects come first). The reactions that cause a loss are found by splitting
% the set in halves, and the set that is left is checked over all wider reactions.
% If the blocked reactions lose range with none of the others fixed, the ones
% that do (a range that the analysis missed) are freed one by one and stay free
% (thinFree), the other blocked reactions stay fixed. A loss that is not found
% again in that search comes from the tolerance of the solver, and all stay fixed.
% Reactions that are freed give a larger polytope, so a wider reaction that keeps
% its range with a set fixed keeps it with a part of the set.
n = numel(model.rxns);
lb0 = model.lb(:);
ub0 = model.ub(:);
w = fb(:, 2) - fb(:, 1);
thin = (w < minFluxWidth) & (ub0 > lb0);
blockedWidth = min(1e-9, minFluxWidth);
blocked = find(thin & w < blockedWidth);
cand = find(thin & w >= blockedWidth);
wide = find((w >= minFluxWidth) & (ub0 > lb0));
[~, ix] = sort(w(wide));
wide = wide(ix);                % narrowest first: the most likely to be affected
nQuick = 25;
accepted = cand;
freed = zeros(0, 1);            % blocked reactions that were freed because they take range away
if ~isempty(cand)
    suspects = zeros(0, 1);     % wider reactions known to lose range with some set
    for iter = 1:6
        order = [suspects; wide(~ismember(wide, suspects))];
        lost = rangeLost(blocked, accepted, order, nQuick);
        if isempty(lost)
            break
        end
        suspects = [lost; suspects(~ismember(suspects, lost))];
        if isempty(accepted)
            % the blocked reactions themselves take range away (a range that the
            % analysis missed): free the ones that do, keep the others fixed
            kept = keepBlocked(blocked, suspects);
            if numel(kept) == numel(blocked)
                break           % the loss is not found again: an error of the solver, not of the fixed set
            end
            freed = [freed; blocked(~ismember(blocked, kept))];
            blocked = kept;
            if iter == 6
                blocked = zeros(0, 1);
                break
            end
            continue
        end
        resolved = resolve(accepted, suspects);
        if isequal(resolved, accepted) || iter == 6
            resolved = zeros(0, 1);     % the effects of the parts add up: leave all of them free
        end
        accepted = resolved;
    end
end
fixedRxns = sort([blocked; accepted]);
thinFree = sort(unique([cand(~ismember(cand, accepted)); freed]));
[lb, ub] = pin(fixedRxns);

    function [lbf, ubf] = pin(idx)
        [lbf, ubf] = pinAtVertex(model, fb, idx);
    end

    function lostIdx = rangeLost(set1, set2, check, quick, anyOnly)
        % The reactions of check (in this order) that lose range when set1 and set2 are
        % fixed: those among the first quick reactions if there are any, else all.
        % With anyOnly the search may stop at the first loss that is found.
        lostIdx = zeros(0, 1);
        if isempty(check)
            return
        end
        if nargin < 5
            anyOnly = false;
        end
        [lbf, ubf] = pin([set1; set2]);
        m = model;
        m.lb = lbf;
        m.ub = ubf;
        for part = {1:min(quick, numel(check)), quick+1:numel(check)}
            idx = check(part{1});
            if isempty(idx)
                continue
            end
            tol = 1e-3*w(idx) + 0.1*minFluxWidth;
            loss = rangeLoss(m, idx, fb(idx, :), tol, runParallel && numel(idx) > 10, anyOnly);
            hit = loss > tol;
            if any(hit)
                [~, k] = sort(loss(hit), 'descend');
                hitIdx = idx(hit);
                lostIdx = hitIdx(k);
                return
            end
        end
    end

    function cur = keepBlocked(cur, check)
        % remove from the blocked reactions cur those that take range away from
        % the reactions of check: the last element of the shortest losing prefix
        % is found by halving and removed, until no prefix loses range
        while ~isempty(cur) && ~isempty(rangeLost(zeros(0, 1), cur, check, 10, true))
            lo = 1;
            hi = numel(cur);        % the prefix cur(1:hi) loses range
            while lo < hi
                mid = floor((lo + hi)/2);
                if ~isempty(rangeLost(zeros(0, 1), cur(1:mid), check, 10, true))
                    hi = mid;
                else
                    lo = mid + 1;
                end
            end
            cur(hi) = [];
        end
    end

    function acc = resolve(set2, check)
        % the reactions of set2 (which lose range together) that can be fixed, tested
        % on the reactions of check
        if isscalar(set2)
            acc = zeros(0, 1);
            return
        end
        half = floor(numel(set2)/2);
        acc = zeros(0, 1);
        for part = {set2(1:half), set2(half+1:end)}
            if isempty(rangeLost(blocked, part{1}, check, 10, true))
                acc = [acc; part{1}]; %#ok<AGROW>
            else
                acc = [acc; resolve(part{1}, check)]; %#ok<AGROW>
            end
        end
    end
end

function [lbf, ubf, x] = pinAtVertex(model, fb, idx)
% Fix the reactions idx to the end of their range nearest to zero in one
% feasible flux distribution x (returned), clipped to the bounds.
lbf = model.lb(:);
ubf = model.ub(:);
x = [];
if isempty(idx)
    return
end
m = model;
m.c = zeros(numel(model.rxns), 1);
m.c(idx) = -(1 - 2*(sum(fb(idx, :), 2) < 0));
s1 = solveLP(m);
if isempty(s1.x)
    m.c(:) = 0;
    s1 = solveLP(m);
end
x = s1.x;
v = min(max(x(idx), lbf(idx)), ubf(idx));
lbf(idx) = v;
ubf(idx) = v;
end

function loss = rangeLoss(model, idx, fb0, tol, runParallel, anyOnly)
% Range that the reactions idx lose in model compared with the ranges fb0
% (minimal and maximal flux before). The value is exact for every reaction
% that loses more than tol; for the others it is at most tol.
%
% A flux variability analysis takes two linear programs per reaction. Here
% every solution is also inspected: a reaction that is within a twentieth of
% tol of its old minimum or maximum in it has that end verified, and the
% program for that end is skipped. The verified end of a reaction is solved
% after all if the loss of the other end plus the slack could exceed tol. The
% programs continue from the basis of the previous one. The reactions are
% split over the workers; every worker inspects the solutions of its own.
k = numel(idx);
loss = zeros(k, 1);
nW = parallelWorkersRAVEN(runParallel);
nChunk = 1;
if nW > 0
    pool = gcp;                 % starts the pool if there is none
    nChunk = max(1, min(k, pool.NumWorkers));
end
pos = cell(nChunk, 1);
for c = 1:nChunk
    pos{c} = c:nChunk:k;      % keeps the order within the chunk
end
parts = cell(nChunk, 1);
model.c = zeros(numel(model.rxns), 1);
parfor (c = 1:nChunk, nW)
    parts{c} = rangeLossChunk(model, idx(pos{c}), fb0(pos{c}, :), tol(pos{c}), anyOnly);
end
for c = 1:nChunk
    loss(pos{c}) = parts{c};
end
end

function [loss, nSolved] = rangeLossChunk(model, idx, fb0, tol, anyOnly)
k = numel(idx);
nSolved = 0;
loss = zeros(k, 1);
slack = 0.05*tol;
okMin = false(k, 1);
okMax = false(k, 1);
hs = [];
for a = 1:k
    lossEnd = NaN(1, 2);        % loss at the maximum and at the minimum, NaN if verified
    failed = false;
    for e = [1 2]
        if (e == 1 && okMax(a)) || (e == 2 && okMin(a))
            continue
        end
        [x, hs] = solveEnd(model, idx, idx(a), 3 - 2*e, hs);
        nSolved = nSolved + 1;
        if isempty(x)
            failed = true;
            break
        end
        if e == 1
            lossEnd(1) = fb0(a, 2) - x(a);
        else
            lossEnd(2) = x(a) - fb0(a, 1);
        end
        okMax = okMax | x >= fb0(:, 2) - slack;
        okMin = okMin | x <= fb0(:, 1) + slack;
    end
    if failed
        loss(a) = Inf;
    else
        unknown = isnan(lossEnd);
        if nnz(unknown) == 1 && sum(lossEnd(~unknown)) + slack(a) > tol(a)
            % the verified end could decide the sum: solve it as well
            e = find(unknown);
            [x, hs] = solveEnd(model, idx, idx(a), 3 - 2*e, hs);
            nSolved = nSolved + 1;
            if isempty(x)
                lossEnd(e) = Inf;
            elseif e == 1
                lossEnd(1) = fb0(a, 2) - x(a);
            else
                lossEnd(2) = x(a) - fb0(a, 1);
            end
        end
        loss(a) = sum(lossEnd, 'omitnan');
        if ~isfinite(loss(a))
            loss(a) = Inf;
        end
    end
    if anyOnly && loss(a) > tol(a)
        return
    end
end
end

function [x, hs] = solveEnd(model, idx, j, sgn, hs)
% maximum (sgn 1) or minimum (sgn -1) of reaction j; x holds the fluxes of idx
model.c(j) = sgn;
[sol, hsNew] = solveLP(model, [], [], hs);
if isempty(sol.f) || isempty(sol.x)
    x = [];
    return
end
hs = hsNew;
x = sol.x(idx);
end
