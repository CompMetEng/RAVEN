function [solutions, info] = sampleCRHMC(model, nSamples, thinning, nBurnin, seed, fixedWidthTol, nSketch, allowedBounds, runParallel)
% sampleCRHMC  Constrained Riemannian Hamiltonian Monte Carlo flux sampling.
%
% Draws nSamples flux vectors from the uniform distribution over the flux
% polytope {v : S*v = 0, lb <= v <= ub}, using Constrained Riemannian
% Hamiltonian Monte Carlo (CRHMC; Kook, Lee, Narayanan and Shen 2022, NeurIPS,
% arXiv:2209.04190), the algorithm of the MATLAB package PolytopeSampler
% (Chen et al. 2023). The chain moves on the affine subspace S*v = 0 with the
% Hessian of the logarithmic barrier of the bounds as Riemannian metric, so
% the step shrinks automatically near a bound and stretches along the long
% directions of the polytope. The method needs neither rounding nor a nullspace
% basis, works with the sparse stoichiometric matrix, and mixes faster than
% sampleACHR and sampleCHRR on large and on thin, ill-conditioned polytopes
% such as enzyme-constrained models.
%
% Constraints to condition on (for example a biomass lower bound or measured
% exchange fluxes) are set on the model before the call.
%
% Parameters
% ----------
% model : struct
%     a model structure. Every reaction must have a finite range, either from
%     its own bounds or implied by the other constraints.
% nSamples : double
%     number of flux vectors to return (default 1000).
% thinning : double
%     CRHMC iterations between recorded samples (default 1). An iteration is
%     one Hamiltonian trajectory of several implicit integrator steps, much
%     longer than a hit-and-run step, so the default is far lower than that
%     of sampleACHR and sampleCHRR.
% nBurnin : double
%     iterations discarded before the first recorded sample. The step size is
%     tuned during these iterations (default 100).
% seed : double
%     random seed for reproducibility (default: current RNG state).
% fixedWidthTol : double
%     a reaction whose allowed flux range is narrower than this is treated as
%     stoichiometrically fixed, which keeps the polytope full-dimensional
%     (default 1e-5). All fixed reactions are set to the values of one point
%     of the polytope (found by an LP that maximises the distance to the
%     bounds of the other reactions), so that they are consistent with each
%     other. A larger value removes thin directions and so improves the
%     conditioning, at the price of ignoring the variation in them: on
%     yeast-GEM, 1e-3 leaves 1047 dimensions and 0.1 leaves 1036. The
%     MATLAB package PolytopeSampler fixes the same thin reactions.
% nSketch : double
%     number of random probe vectors that estimate the leverage scores in
%     every integrator step. 0 (default) computes them exactly, which costs
%     one triangular solve per reaction and step and dominates the run time
%     of large models. A positive value (for example 32) is much cheaper but
%     approximate: the estimate uses a fixed set of probes, so the
%     integrator stays reversible, but the chain is only approximately
%     uniform, with an error that shrinks as nSketch grows (on the E. coli
%     textbook model with 8 probes the standard deviations came out about
%     10% too narrow). It is used only if the matrix has more than
%     4*nSketch rows.
% allowedBounds : double
%     optional nRxns-by-2 matrix with the minimum and maximum flux of every
%     reaction, as returned by getAllowedBounds ([minF, maxF]). Pass it to
%     reuse a flux variability analysis that was already done, which is the
%     slowest step on large models. Default []: it is computed here.
% runParallel : logical
%     run the flux variability analysis in parallel, as in getAllowedBounds
%     (default true). Ignored if allowedBounds is given.
%
% Returns
% -------
% solutions : double
%     nRxns-by-nSamples matrix of sampled flux distributions.
% info : struct
%     .nDimensions : dimension of the sampled flux polytope
%     .fixedRxns   : IDs of reactions treated as fixed
%     .acceptRate  : fraction of accepted trajectories after burn-in
%     .failRate    : fraction of trajectories rejected because an implicit
%                    solve did not converge, after burn-in
%     .stepSize    : integrator step size after tuning
%     .nSteps      : integrator steps per trajectory
%
% Notes
% -----
% Reactions are bounded by the intersection of their own bounds and their
% flux variability range (getAllowedBounds), which removes unbounded directions
% without changing the polytope. Each integrator step factorises a sparse
% matrix with one row per independent metabolite.
%
% See also
% --------
% randomSampling, sampleACHR, sampleCHRR

if nargin < 2 || isempty(nSamples);      nSamples = 1000;      end
if nargin < 3 || isempty(thinning);      thinning = 1;         end
if nargin < 4 || isempty(nBurnin);       nBurnin = 100;        end
if nargin < 5;                           seed = [];            end
if nargin < 6 || isempty(fixedWidthTol); fixedWidthTol = 1e-5; end
if nargin < 7 || isempty(nSketch);       nSketch = 0;          end
if nargin < 8;                           allowedBounds = [];   end
if nargin < 9 || isempty(runParallel);   runParallel = true;   end
if ~isempty(seed)
    rng(seed);
end

nRxns = numel(model.rxns);
S  = sparse(model.S);
lb = model.lb(:);
ub = model.ub(:);

% ---- Fold implicitly-fixed reactions into the right-hand side ----
% A reaction with ~zero flux range is determined by stoichiometry; keeping it
% as a bound would leave the polytope without interior. Fix it at its unique
% value instead, and tighten every other bound to the flux variability range.
if isempty(allowedBounds)
    [minF, maxF] = getAllowedBounds(model, 'runParallel', runParallel);
else
    if ~isequal(size(allowedBounds), [nRxns, 2])
        error('RAVEN:badInput', ...
            'sampleCRHMC: allowedBounds must be an nRxns-by-2 matrix [minF, maxF].');
    end
    minF = allowedBounds(:, 1);
    maxF = allowedBounds(:, 2);
end
minF = minF(:); maxF = maxF(:);
width = maxF - minF;
fixed = width < fixedWidthTol;
fixedVals = (maxF + minF) / 2;
lbF = max(lb, minF);
ubF = min(ub, maxF);
if any(fixed)
    % The middle of the range of each fixed reaction is not consistent with
    % the others at the accuracy of the variability analysis. Fix them at the
    % values of one point of the polytope instead, which is as far from the
    % bounds of all other reactions as possible.
    fixedVals(fixed) = fixedValues(S, minF, maxF, lbF, ubF, fixed);
end
free = ~fixed;

v0 = zeros(nRxns, 1);
v0(fixed) = fixedVals(fixed);

info = struct();
info.fixedRxns = model.rxns(fixed);

A = S(:, free);
b = -S(:, fixed) * fixedVals(fixed);
l = lbF(free);
u = ubF(free);

if any(~isfinite(l)) || any(~isfinite(u))
    error('RAVEN:sampling', ['sampleCRHMC: the flux polytope is unbounded. ' ...
        'Give every reaction that can carry unbounded flux a finite bound.']);
end

% ---- Keep a maximal set of independent rows of A ----
keep = independentRows(A);
A = A(keep, :);
b = b(keep);
nFree = size(A, 2);
mRows = size(A, 1);
d = nFree - mRows;
info.nDimensions = d;
if d <= 0
    % The flux space is a single point; there is nothing to sample.
    x = ((l + u) / 2);
    if mRows > 0
        x = x - A' * ((A * A') \ (A * x - b));
    end
    v0(free) = x;
    solutions = repmat(v0, 1, nSamples);
    info.acceptRate = NaN;
    info.stepSize = NaN;
    info.nSteps = 0;
    return;
end

% Fill-reducing ordering of A*diag(h)*A', which has the pattern of A*A'.
perm = symamd(spones(A) * spones(A)');
Ap = A(perm, :);
ctx = struct('A', A, 'Ap', Ap, 'perm', perm, 'l', l, 'u', u);
[ctx.mI, ctx.mJ, ctx.mK, ctx.mV] = pairProducts(Ap);
% Constant added to the metric. The matrix M = A*diag(1/g)*A' loses numerical
% positive definiteness if the ranges of the reactions span more than about
% 1e13 in 1/g (on yeast-GEM, ranges from 1e-5 to 2000). Any smooth metric
% gives a valid sampler, so a constant that caps 1/g at 1e13 times its
% smallest value at the centre of the box does not change the distribution;
% it is negligible unless the ranges are that extreme.
ctx.eps0 = 1e-13 * max(8 ./ (u - l).^2);
ctx.nSketch = 0;
if nSketch > 0 && mRows > 4 * nSketch
    ctx.nSketch = nSketch;
    ctx.probes = sign(rand(mRows, nSketch) - 0.5);   % fixed for the whole run
end

% ---- Interior starting point: the analytic centre ----
% An LP gives a point of A*x = b that is as far as possible from the bounds
% relative to the range of each reaction; Newton steps then centre it.
x = crhmcStart(A, b, l, u);
x = crhmcCenter(A, b, ctx, x);

% ---- Sampler settings ----
nSteps = 16;                 % integrator steps per trajectory
eta = 0.1 / sqrt(d) * 2;     % initial step size, tuned during burn-in
eta0 = eta;
targetFail = 0.005;         % tolerated rate of non-converged implicit solves
seenBad = false;
logEta = zeros(max(nBurnin, 1), 1);
nBad = 0;
total = nBurnin + thinning * nSamples;
solutions = zeros(nRxns, nSamples);
rec = 0;
nAcc = 0;
nTry = 0;

% Factorisation of A*A' for the recorded samples' projection onto A*x = b.
[RA, ~, pA] = chol(A * A', 'vector');

st = crhmcState(x, ctx, true);
for it = 1:total
    % Fresh momentum, s ~ N(0, g(x)).
    s = sqrt(st.g) .* randn(nFree, 1);
    H0 = crhmcEnergy(st, s, ctx);

    xNew = x; sNew = s; stNew = st;
    ok = true;
    for k = 1:nSteps
        [xNew, sNew, stNew, ok, bad] = crhmcStep(xNew, sNew, stNew, eta, ctx);
        if ~ok
            break;
        end
    end

    if ok
        dH = crhmcEnergy(stNew, sNew, ctx) - H0;
        accProb = min(1, exp(-dH));
        if ~isfinite(accProb); accProb = 0; end
    else
        accProb = 0;
    end
    accept = rand < accProb;
    if accept
        x = xNew;
        st = stNew;
    end

    if it <= nBurnin
        % Tune the step size on the rate of implicit solves that do not
        % converge, which reject a trajectory whose reverse could have
        % succeeded and so bias the chain (a trajectory that leaves the
        % polytope is a legitimate rejection). Grow the step until the first
        % failure, then use a Robbins-Monro rule that settles at targetFail.
        % The acceptance probability only caps the step from above.
        if bad
            if seenBad
                eta = eta * exp(-(1 - targetFail));
            else
                eta = eta * 0.5;
            end
            seenBad = true;
        else
            if seenBad
                eta = eta * exp(targetFail);
            else
                eta = eta * 1.1;
            end
            if ok && accProb < 0.7
                eta = eta * exp(0.5 * (accProb - 0.7));
            end
        end
        logEta(it) = log(eta);
        if eta < 1e-4 * eta0
            error('RAVEN:sampling', ['sampleCRHMC: the integrator fails even ' ...
                'for tiny steps; the polytope is too ill-conditioned. ' ...
                'Try a larger fixedWidthTol.']);
        end
        if it == nBurnin
            % Freeze the step at the typical value of the second half of the
            % burn-in, a little below it for margin.
            eta = 0.7 * exp(mean(logEta(ceil(nBurnin/2):nBurnin)));
        end
    else
        nTry = nTry + 1;
        nAcc = nAcc + accept;
        nBad = nBad + bad;
    end

    if it > nBurnin && mod(it - nBurnin, thinning) == 0
        rec = rec + 1;
        xr = x;
        r = A * xr - b;
        xr = xr - A' * crhmcSolve(RA, pA, r, A);
        v = v0;
        v(free) = xr;
        solutions(:, rec) = v;
    end
end

info.acceptRate = nAcc / max(nTry, 1);
info.stepSize = eta;
info.failRate = nBad / max(nTry, 1);
info.nSteps = nSteps;
end

% =========================================================================
%  Local functions
% =========================================================================

function keep = independentRows(A)
% Indices of a maximal set of linearly independent rows of A.
m = size(A, 1);
if m == 0
    keep = zeros(0, 1);
    return;
end
nz = find(full(sum(abs(A), 2)) > 0);          % drop empty rows
if isempty(nz)
    keep = zeros(0, 1);
    return;
end
B = A(nz, :);
if size(B, 1) <= 1500
    [~, R, p] = qr(full(B'), 'vector');
else
    [~, R, p] = qr(B', 'vector');
end
dR = full(abs(diag(R)));
if isempty(dR)
    keep = zeros(0, 1);
    return;
end
r = sum(dR > max(size(B)) * eps(max(dR)) * 10);
keep = sort(nz(p(1:r)));
end

function x = crhmcCenter(A, b, ctx, x)
% Analytic centre of {A*x = b, l < x < u}: minimise the log barrier by
% infeasible-start Newton steps (Boyd and Vandenberghe 2004, section 10.3),
% from the point x inside the bounds. The centre is far from every bound and
% so a good start of the chain. Every iterate stays strictly inside the
% bounds, so the result is a strictly interior point whenever the polytope
% has an interior.
m = size(A, 1);
y = zeros(m, 1);
scaleB = 1 + norm(b, inf);
converged = false;
for it = 1:100
    % Next to a bound the matrix can be numerically singular; a small
    % diagonal term then gives an inexact Newton step, which is enough here.
    for jitter = [0, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6]
        st = crhmcState(x, ctx, false, jitter);
        if st.valid
            break;
        end
    end
    if ~st.valid
        break;
    end
    g1 = barrierGrad(x, ctx);
    t = st.h .* g1;
    rp = b - A * x;
    yNew = -crhmcSolve(st.R, ctx.perm, rp + A * t, A);
    dx = -t - st.h .* (A' * yNew);
    dy = yNew - y;
    lam2 = dx' * (st.g .* dx);
    % lam2/2 bounds the distance to the centre in barrier value; a start of
    % the chain does not need more. The residual rp is repaired below.
    if lam2 < 1e-2 && norm(rp, inf) <= 1e-3 * scaleB
        converged = true;
        break;
    end
    % Longest step that keeps x strictly inside the bounds.
    amax = inf;
    up = dx > 0;  dn = dx < 0;
    if any(up); amax = min(amax, min((ctx.u(up) - x(up)) ./ dx(up))); end
    if any(dn); amax = min(amax, min((ctx.l(dn) - x(dn)) ./ dx(dn))); end
    alpha = min(1, 0.99 * amax);
    r0 = norm([g1 + A' * y; A * x - b]);
    while alpha > 1e-12
        xn = x + alpha * dx;
        yn = y + alpha * dy;
        r1 = norm([barrierGrad(xn, ctx) + A' * yn; A * xn - b]);
        if r1 <= (1 - 0.01 * alpha) * r0
            break;
        end
        alpha = alpha / 2;
    end
    if alpha <= 1e-12
        break;
    end
    x = xn; y = yn;
end
% Return to A*x = b with weighted projections (the solve is only as accurate
% as the conditioning of M allows, so repeat on the remaining residual).
if converged
    for k = 1:10
        rp = b - A * x;
        if norm(rp, inf) <= 1e-9 * scaleB
            break;
        end
        for jitter = [0, 1e-14, 1e-12, 1e-10, 1e-8]
            st = crhmcState(x, ctx, false, jitter);
            if st.valid
                break;
            end
        end
        if ~st.valid
            break;
        end
        dx = st.h .* (A' * crhmcSolve(st.R, ctx.perm, rp, A));
        up = dx > 0;  dn = dx < 0;
        amax = inf;
        if any(up); amax = min(amax, min((ctx.u(up) - x(up)) ./ dx(up))); end
        if any(dn); amax = min(amax, min((ctx.l(dn) - x(dn)) ./ dx(dn))); end
        x = x + min(1, 0.5 * amax) * dx;
    end
    converged = norm(b - A * x, inf) <= 1e-6 * scaleB;
end
if ~converged || any(x <= ctx.l) || any(x >= ctx.u)
    error('RAVEN:sampling', ['sampleCRHMC: could not find a point strictly ' ...
        'inside the flux polytope. It has no interior or is lower-dimensional ' ...
        'than detected; increase fixedWidthTol.']);
end
end

function vals = fixedValues(S, minF, maxF, l, u, fixed)
% Flux values for the fixed reactions: a point of S*v = 0 with the largest
% relative distance r to the bounds of the free reactions, with the fixed
% reactions inside their variability range.
[m, n] = size(S);
fi = find(~fixed);
w = (u(fi) - l(fi)) / 2;
k = numel(fi);
Ex = sparse(1:k, fi, 1, k, n);
prob.A = [S, sparse(m, 1);
          -Ex, sparse(w);
          Ex,  sparse(w)];
prob.a = prob.A;
prob.b = [zeros(m, 1); -l(fi); u(fi)];
prob.csense = [repmat('E', 1, m), repmat('L', 1, 2*k)];
prob.c = [zeros(n, 1); -1];
prob.osense = 1;
lbx = -inf(n, 1); ubx = inf(n, 1);
lbx(fixed) = minF(fixed); ubx(fixed) = maxF(fixed);
prob.lb = [lbx; 0];
prob.ub = [ubx; 1];
prob.vartype = repmat('C', 1, n + 1);
sol = optimizeProb(prob, [], false);
if ~checkSolution(sol)
    error('RAVEN:sampling', ...
        'sampleCRHMC: could not find a feasible point of the flux polytope.');
end
vals = sol.full(fixed);
end

function x = crhmcStart(A, b, l, u)
% Point of A*x = b with the largest relative distance r to both bounds of
% every variable: max r s.t. A*x = b, l + r*w <= x <= u - r*w, w = (u-l)/2.
[m, n] = size(A);
w = (u - l) / 2;
prob.A = [sparse(A), sparse(m, 1);
          -speye(n), sparse(w);
          speye(n),  sparse(w)];
prob.a = prob.A;
prob.b = [b; -l; u];
prob.csense = [repmat('E', 1, m), repmat('L', 1, 2*n)];
prob.c = [zeros(n, 1); -1];
prob.osense = 1;
prob.lb = [-inf(n, 1); 0];
prob.ub = [inf(n, 1); 1];
prob.vartype = repmat('C', 1, n + 1);
sol = optimizeProb(prob, [], false);
if ~checkSolution(sol)
    error('RAVEN:sampling', ...
        'sampleCRHMC: could not find a feasible point of the flux polytope.');
end
x = sol.full(1:n);
end

function g1 = barrierGrad(x, ctx)
g1 = -1 ./ (x - ctx.l) + 1 ./ (ctx.u - x);
end

function b = crhmcBarrier(x, ctx)
% Derivatives of the log barrier at x: metric g, its inverse h and the third
% derivative t3. valid is false if x is not strictly inside the bounds.
dl = x - ctx.l;
du = ctx.u - x;
b.valid = all(dl > 0) && all(du > 0);
if ~b.valid
    b.g = []; b.h = []; b.t3 = [];
    return;
end
b.g  = 1 ./ dl.^2 + 1 ./ du.^2 + ctx.eps0;
b.t3 = 2 ./ du.^3 - 2 ./ dl.^3;     % third derivative of the barrier
b.h  = 1 ./ b.g;
end

function st = crhmcState(x, ctx, wantLeverage, jitter)
% Barrier derivatives, the Cholesky factor of M = A*diag(1/g)*A' and, on
% request, the leverage ell_i = a_i' * M^-1 * a_i / g_i of every variable.
if nargin < 4; jitter = 0; end
st = crhmcBarrier(x, ctx);
st.R = []; st.logdetM = NaN; st.ell = [];
if ~st.valid
    return;
end
M = sparse(ctx.mI, ctx.mJ, ctx.mV .* st.h(ctx.mK), numel(ctx.perm), numel(ctx.perm));
if jitter > 0
    M = M + jitter * max(diag(M)) * speye(size(M, 1));
end
[R, flag] = chol(M);
if flag ~= 0
    st.valid = false;
    return;
end
st.R = R;
st.logdetM = 2 * sum(log(full(diag(R))));
if wantLeverage
    if ctx.nSketch > 0
        % Fixed random probes: sig_i = |Y' a_i|^2 / k with Y = R \ probes.
        V = ctx.Ap' * (R \ ctx.probes);
        sig = sum(V.^2, 2) / ctx.nSketch;
    else
        sig = leverage(ctx.Ap, R);
    end
    st.ell = sig .* st.h;
end
end

function [I, J, K, V] = pairProducts(Ap)
% Entries of M = Ap*diag(h)*Ap' as a sum over the columns k of Ap of
% h(k) * Ap(i,k) * Ap(j,k), for every pair (i,j) of rows that share a column.
% sparse(I, J, V.*h(K)) assembles M directly, which is much cheaper than two
% sparse products and a permutation at every integrator iteration.
[r, c, v] = find(Ap);
n = size(Ap, 2);
cnt = accumarray(c, 1, [n 1]);
start = [0; cumsum(cnt)];
nPairs = sum(cnt.^2);
I = zeros(nPairs, 1); J = I; K = I; V = I;
pos = 0;
for k = 1:n
    idx = start(k) + (1:cnt(k));
    rk = r(idx); vk = v(idx);
    [a, b] = ndgrid(1:cnt(k), 1:cnt(k));
    q = pos + (1:numel(a));
    I(q) = rk(a(:)); J(q) = rk(b(:)); K(q) = k; V(q) = vk(a(:)) .* vk(b(:));
    pos = pos + numel(a);
end
end

function sig = leverage(Ap, R)
% sig_i = a_i' * M^-1 * a_i, from the permuted columns of A and chol(M).
n = size(Ap, 2);
sig = zeros(n, 1);
chunk = 400;
Rt = R';
for c = 1:chunk:n
    idx = c:min(c + chunk - 1, n);
    Z = Rt \ full(Ap(:, idx));
    sig(idx) = sum(Z.^2, 1)';
end
end

function z = crhmcSolve(R, perm, y, A, ~) %#ok<INUSD>
% Solve M*z = y given the factor R of M(perm,perm).
w = R \ (R' \ y(perm));
z = zeros(size(y));
z(perm) = w;
end

function [q, r] = crhmcVelocity(st, s, ctx)
% q = P(x)*s, the velocity dx/dt of the Hamiltonian system, and the
% multiplier r = M^-1 * A * (h.*s).
t = st.h .* s;
r = crhmcSolve(st.R, ctx.perm, ctx.A * t, ctx.A);
q = st.h .* (s - ctx.A' * r);
end

function gx = crhmcGradX(st, s, ctx)
% Gradient of the Hamiltonian with respect to x at fixed momentum s.
q = crhmcVelocity(st, s, ctx);
gx = 0.5 * st.t3 .* (st.h .* (1 - st.ell) - q.^2);
end

function H = crhmcEnergy(st, s, ctx)
% H(x,s) = 1/2 log det g + 1/2 log det(A*g^-1*A') + 1/2 s'*P(x)*s.
t = st.h .* s;
r = crhmcSolve(st.R, ctx.perm, ctx.A * t, ctx.A);
kin = s' * t - (ctx.A * t)' * r;
H = 0.5 * sum(log(st.g)) + 0.5 * st.logdetM + 0.5 * kin;
end

function [x2, s2, st2, ok, bad] = crhmcStep(x, s, st, eta, ctx)
% One generalised leapfrog step (Girolami and Calderhead 2011) with
% fixed-point solves of the two implicit equations. ok is false if the step
% cannot be taken; bad is true if that is because a solve did not converge
% (as opposed to the end point lying outside the polytope).
tol = 1e-9;
maxIter = 50;
nRefine = 4;      % refinements of the multiplier per position iterate
ok = false;
bad = true;
x2 = x; s2 = s; st2 = st;

% Half step of the momentum: sh = s - eta/2 * dH/dx(x, sh).
sh = s - 0.5 * eta * crhmcGradX(st, s, ctx);     % explicit Euler start
for k = 1:maxIter
    snew = s - 0.5 * eta * crhmcGradX(st, sh, ctx);
    done = norm(snew - sh, inf) <= tol * (1 + norm(sh, inf));
    sh = snew;
    if done
        break;
    end
end
if ~done || ~all(isfinite(sh))
    return;
end

% Full step of the position: x2 = x + eta/2 * (P(x)*sh + P(x2)*sh).
% P(x2)*sh needs the multiplier nu of M(x2)*nu = A*(h2.*sh). Instead of
% factorising M at every iterate, nu is refined together with x2 by
% iterative refinement with the factor of M(x), which is exact at x and
% close to M(x2) for a small step; only the end point is factorised.
[q1, nu] = crhmcVelocity(st, sh, ctx);
xn = x + eta * q1;
xPrev = x;
done = false;
for k = 1:maxIter
    bn = crhmcBarrier(xn, ctx);
    if ~bn.valid
        % An iterate outside the polytope does not mean the exact solution
        % is: pull it back towards the last valid iterate and carry on.
        for j = 1:10
            xn = 0.5 * (xn + xPrev);
            bn = crhmcBarrier(xn, ctx);
            if bn.valid
                break;
            end
        end
        if ~bn.valid
            return;
        end
    end
    xPrev = xn;
    % The factor of M(x) is a good preconditioner only while h changes little
    % between x and the iterate; next to a bound it can make the refinement
    % diverge. After a few position iterations use the factor at the iterate.
    Rn = st.R;
    if k > 6
        stn = crhmcState(xn, ctx, false);
        if stn.valid
            Rn = stn.R;
        end
    end
    for j = 1:nRefine
        rho = ctx.A * (bn.h .* (sh - ctx.A' * nu));
        dnu = crhmcSolve(Rn, ctx.perm, rho, ctx.A);
        nu = nu + dnu;
        if norm(dnu, inf) <= 1e-3 * tol * (1 + norm(nu, inf))
            break;
        end
    end
    q2 = bn.h .* (sh - ctx.A' * nu);
    xnew = x + 0.5 * eta * (q1 + q2);
    done = norm(xnew - xn, inf) <= tol * (1 + norm(xn, inf)) && ...
        norm(dnu, inf) <= tol * (1 + norm(nu, inf));
    xn = xnew;
    if done
        break;
    end
end
if ~done
    return;
end
st2 = crhmcState(xn, ctx, true);
if ~st2.valid
    bad = false;
    return;
end
bad = false;

% Second half step of the momentum (explicit).
s2 = sh - 0.5 * eta * crhmcGradX(st2, sh, ctx);
x2 = xn;
ok = all(isfinite(s2));
end
