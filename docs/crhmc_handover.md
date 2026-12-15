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
