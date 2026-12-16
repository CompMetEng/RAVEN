# CRHMC sampling: handover

Constrained Riemannian Hamiltonian Monte Carlo (Kook, Lee, Narayanan and Shen 2022, NeurIPS; the algorithm of PolytopeSamplerMatlab) is added to RAVEN as `sampleCRHMC` and `randomSampling(model, n, 'method', 'crhmc')`, and to raven-toolbox as `random_sampling(model, n, method="crhmc")`. It is a native implementation; no Python package implements CRHMC.

## What was done

* RAVEN: `src/analysis/sampleCRHMC.m`, dispatch and help text in `randomSampling.m`, tests in `tests/function_tests/tSampling.m`, an Unreleased entry in `CHANGELOG.md`.
* raven-toolbox (branch `feat/crhmc-sampling`, from `develop`): `_CRHMCProblem` and `_sample_crhmc` in `analysis/flux_sampling.py`, dispatch in `analysis/sampling.py` (`thinning` and `warmup` default to `None`, and the method picks them), tests in `tests/test_analysis_flux_sampling.py`, an Unreleased entry in `CHANGELOG.md`.

## How it works

* Fixed reactions (flux variability range below `fixedWidthTol`) go to the right-hand side; the other bounds are tightened to the flux variability range, so the polytope is bounded. An unbounded flux raises an error.
* Dependent rows of S are dropped. The start is an LP point with the largest relative distance to the bounds, followed by damped Newton steps to the analytic centre.
* The metric is the Hessian of the log barrier of the bounds. The Hamiltonian is `1/2 log det g + 1/2 log det(A g^-1 A') + 1/2 s' P s` with `s ~ N(0, g)`. The integrator is a generalised leapfrog with fixed-point solves, 16 steps per trajectory, and a Metropolis test.
* Defaults: `thinning` 1 and `nBurnin` 100 (one step is a whole trajectory). The step size is tuned during burn-in towards 0.9 acceptance, and then cut to a third.

## Pitfalls found

* A failed implicit solve rejects a trajectory whose reverse could have succeeded, which biases the chain (too narrow, correlations too weak). The tuning therefore shrinks the step hard on a failure and keeps a margin after burn-in. Do not tune for the highest acceptance rate alone.
* A smaller step mixes more slowly, so the steps per trajectory were raised from 8 to 16.
* Checks that caught these: the gradient against finite differences, the energy error against the step size, and a toy polytope with known moments (`R1` mean 2.862, sd 1.681, correlation -0.119 with `R2`).

## Not done

* Genome-scale models are untested. MATLAB uses sparse Cholesky and exact leverage scores per step; Python uses dense Cholesky.
* Speed: 3000 samples of the 95-reaction textbook model took about 34 s in MATLAB; the toy model took about 65 s in Python. Ideas: leverage-score estimates by random projection, Newton instead of fixed-point solves, step-size tuning with dual averaging.
* The HTML documentation is generated and was not regenerated.
* The Python uniformity test is loose, because the chain is short.

## Performance review

Profile of `sampleCRHMC` on the 95-reaction textbook model (400 trajectories of 16 steps, MATLAB profiler):

* About 80% of the time is in `crhmcStep`, and about 60% of the total in `crhmcState`, which builds and factorises `M = A diag(1/g) A'`. It runs about 7 times per integrator step, because the implicit position update is a fixed-point iteration that factorises `M` again at every iterate. The remaining time is in the 100000 `crhmcVelocity` and `crhmcSolve` calls, which are small triangular solves dominated by MATLAB call overhead, and in the leverage scores (one solve with all columns of A per step, 3% here but the dominant cost on large models).
* The setup (`getAllowedBounds`, start point, centring) is a one-off. The first call starts a parallel pool, which takes more than a minute.
* The tuned step size is small (0.04 here, acceptance close to 1), so a trajectory is short and consecutive samples are strongly correlated. Cost per effective sample is therefore higher than the cost per step suggests.

Done: `M` is assembled from precomputed row-pair products with one `sparse` call instead of two sparse products and a permutation (about 30% faster per step, same samples up to rounding).

Ideas, in the order of expected gain:

1. Step size (done: tuned on the rate of non-converged solves, target 0.5%, step frozen at 0.7 times the geometric mean of the second half of burn-in; toy-polytope chains stay unbiased and the step is 0.05 to 0.15 instead of 0.04). Original idea: tune on the rate of failed implicit solves (aim for below 0.5%) instead of acceptance followed by a division by 3. Count only non-convergence as a failure: a step that leaves the polytope is a legitimate rejection. Validate against the toy polytope in `tSampling.m` after any change.
2. Fewer factorisations. Replace the fixed-point iteration for the position by a quasi-Newton (Broyden or Anderson) iteration, or use the implicit midpoint rule of the paper, and give the iteration a better start. A tolerance of 1e-7 instead of 1e-9 saved about 15% in a trial but weakens reversibility, so it was not kept.
3. Leverage scores. Estimate them with a few random probe vectors (Hutchinson) instead of the exact solve with every column, as the reference package does for large models.
4. Large models. Reuse the symbolic analysis of the sparse Cholesky factorisation (the pattern of `M` never changes), and run several chains in parallel for the effective sample size.
5. Python. `_CRHMCProblem` uses dense `M` and dense Cholesky, and Python overhead per step is high; use `scipy.sparse` with CHOLMOD (scikit-sparse) or a sparse LU, and the same pair-product assembly.

### Update: factorisations and leverage scores

* Done: the implicit position update refines the multiplier of `M nu = A (h .* s)` with the factor of the start point (up to 4 refinements per iterate) instead of factorising at every iterate, so only the end point of each step is factorised (about 7 factorisations per step down to 1), and the momentum iteration starts from an explicit Euler step. At a fixed step size this is about 25% faster per step on the textbook model (0.35 to 0.26 ms); the stable step is somewhat smaller (0.10 to 0.075 in one run). Toy-polytope chains remain unbiased.
* Profile after the change: the 29 small triangular solves per step are a third of the step time, factorisation a quarter, the momentum fixed-point iteration (`crhmcGradX`) a fifth, and exact leverage scores only 10% on this small model. The factorisation count mattered less than expected because the model is small (72 rows); the gain should be larger on genome-scale models, which are untested.
* New: the 7th argument `nSketch` of `sampleCRHMC` estimates leverage scores with fixed random probes. The estimate is not the gradient of the energy, so the chain is biased: with 8 probes on the textbook model the standard deviations were about 10% too narrow (median ratio 0.90 against 1.01 for the exact scores). The default stays exact (0). Test it on a large model before using it.
* Next: solves per step (Anderson acceleration of the momentum and position iterations, fewer refinements), a genome-scale benchmark (yeast-GEM), and persistent momentum with one small implicit step per iteration, as in the reference.

### yeast-GEM benchmark (genome scale): not working yet

yeast-GEM (4105 reactions, 2749 metabolites) was loaded with `readYAMLmodel`. Findings:

* `getAllowedBounds` (FVA) takes 382 s with GLPK and 8 workers, and finds 1295 fixed reactions at 1e-7. This is the cost the reference avoids with its interior-point presolve. After removing fixed reactions and dependent rows, A is 1682 by 2789 and the polytope has 1107 dimensions.
* 21 free reactions have an FVA range between 1e-7 and 1e-5 and 127 below 1e-3, while the median range is 7 and the largest 2000. These thin directions break the start point: the LP of `crhmcStart` has a feasibility tolerance of about 1e-7, so its point can lie outside a narrow range (minimum slack -3.5e-8). Fixing the narrow reactions at the middle of their range does not help beyond 1e-5, because the rest of the polytope then becomes infeasible.
* `M = A diag(1/g) A'` is not numerically positive definite at the middle of the box, since 1/g spans 3e-11 to 5e5 (ratio 1.7e16). The constant `ctx.eps0` added to the metric fixes this (any smooth metric is valid, so the distribution does not change); the unmodified metric fails already in the first factorisation.
* The infeasible-start Newton centring (`crhmcCenter`, no LP solver needed) from the middle of the box converges far too slowly on this polytope (the residual falls from 6e3 to 2e3 in 80 iterations), and from the clipped LP point it stalls with a minimum slack of 1e-7 and a Newton decrement of about 1700. The current code runs the LP first, clips the point into the box, and centres it; this passes the tests but does not yet work on yeast-GEM. `sampleCRHMC` raises `RAVEN:sampling` there.
* Therefore no yeast-GEM step timings exist; the measured speedups (about 25% per step) are from the textbook model only.

What the reference does differently, and what is needed: an interior-point presolve in double-double precision that finds the analytic centre and detects fixed and collapsed variables by distance tolerances (`prepare/analytic_center.m`, `Polytope.m`), row and column scaling (`gmscale`), and a dynamic regulariser that is relaxed during warm-up. A MATLAB version needs a primal-dual interior-point method on the central path (not the plain barrier Newton used here), with a measure of how thin each direction is, and probably extended precision for the factorisation.

## Plan

1. Genome-scale start point and conditioning (in progress, blocked as above): primal-dual interior-point centring, thin-direction detection, scaling.
2. yeast-GEM benchmark, old against new per step, then end to end with ESS per second.
3. Replace FVA with interior-point detection of fixed reactions (382 s on yeast-GEM).
4. Fewer solves per step (Anderson acceleration of the momentum and position iterations).
5. Persistent momentum with one implicit step per iteration, as in the reference; revalidate against the toy polytope.
6. Dynamic regulariser, dynamic weights and a stall reset.
7. Port the changes to raven-toolbox (it has neither the pair-product assembly, the tuning, nor the single factorisation) and extend the tests.
