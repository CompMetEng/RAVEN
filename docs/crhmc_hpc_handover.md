# CRHMC sampling: handover to the HPC cluster

This document hands the validation and tuning of `sampleCRHMC` (Constrained Riemannian Hamiltonian Monte Carlo, Kook et al. 2022, [arXiv:2209.04190](https://arxiv.org/abs/2209.04190)) over to a cluster that runs many MATLAB jobs at the same time. The implementation exists and runs on genome-scale models; what is missing is evidence at scale (many independent chains, several models, parameter sweeps) and a default for `fixedWidthTol`. The earlier notes are in [crhmc_handover.md](crhmc_handover.md); this document supersedes its status statements.

## State of the code

| Item | Location | State |
| --- | --- | --- |
| MATLAB implementation | `src/analysis/sampleCRHMC.m`, `randomSampling(..., 'method', 'crhmc')` | works; `tSampling` passes with Gurobi (30 tests) |
| Python port | raven-toolbox, branch `feat/crhmc-sampling`, `analysis/flux_sampling.py` | first version only; lacks every change listed under "Python port" |
| Cluster scripts | `docs/crhmc_hpc/` | written, not yet run; test with one chain before use at scale |

Branch `feat/crhmc-sampling` of `CompMetEng/RAVEN` holds the work (based on `develop`; pull requests have not been opened). The branch `feat/crhmc-sampling` of `SysBioChalmers/raven-toolbox` holds the Python port, merged with `develop` at commit 3019fa2.

## Rules for the work

* Run every LP with Gurobi (`setRavenSolver('gurobi')`). GLPK has looser tolerances and gave misleading results on yeast-GEM.
* Commit messages, comments, documents and results do not mention AI tools.
* `tests/function_tests/tSampling.m` must pass before a commit.
* Do not open pull requests before the maintainer agrees.
* Commit summary tables (CSV) and the notes of each work package to this branch under `docs/crhmc_hpc/results/`. Raw samples stay on the cluster.

## How the sampler works

The flux polytope `{v : S*v = 0, l <= v <= u}` is reduced as follows. Reactions with a flux variability range below `fixedWidthTol` are fixed at the values of one LP point that has the largest relative distance to the bounds of all other reactions. Dependent rows of `S` are removed. The start is the LP point, centred by Newton steps. Each iteration draws a momentum from the local metric (the Hessian of the log barrier of the bounds), integrates 16 generalised leapfrog steps with implicit fixed-point solves, and applies a Metropolis test. The step size is tuned during burn-in on the rate of implicit solves that do not converge (target 0.5 %), and then frozen. Each step needs one sparse Cholesky factorisation, and a constant `eps0` in the metric keeps the matrix positive definite.

`sampleCRHMC(model, nSamples, thinning, nBurnin, seed, fixedWidthTol, nSketch, allowedBounds, runParallel)` takes a precomputed flux variability analysis as an `nRxns`-by-2 matrix.

## Findings that determine the work

**yeast-GEM** (4105 reactions, 2749 metabolites), flux variability analysis with Gurobi and 8 workers: 96 s (382 s with GLPK). 1295 reactions have a range below 1e-7, 21 more below 1e-5, 127 below 1e-3. The median range is 7 and the largest 2000.

**Reference sampler.** PolytopeSamplerMatlab (the MATLAB package of the authors of the method) samples yeast-GEM with the model bounds and `S` as equality constraints: 370 samples in 485 s on one machine. Its presolve keeps 2634 variables, 1589 constraints and 1045 dimensions. It removes all 1316 reactions that were fixed in our analysis and 155 more, with ranges from 1.5e-5 to 0.0811. The narrowest range it keeps is 0.0396.

**Conditioning limit.** The matrix `M = A*diag(1/g)*A'` has entries that span 1e-12 to 4e5 when reactions with ranges between 1e-3 and 0.05 stay in the problem. The factorisation then loses accuracy, an implicit solve fails at every step size once a chain approaches a thin bound (slack of about 3e-7), and the burn-in shrinks the step size to zero. With `fixedWidthTol` 1e-3 this happened with seed 4 and not with seeds 1 to 3. `sampleCRHMC` raises `RAVEN:sampling` when the step size falls below 1e-4 of its start. With `fixedWidthTol` 0.05 seeds 1 and 4 run, with 1044 dimensions (1047 with 1e-3, 1036 with 0.1).

| `fixedWidthTol` | Dimensions | Result of the test |
| --- | --- | --- |
| 1e-5 | not run since the last fixes | the earlier version failed at the start point |
| 1e-3 | 1047 | seeds 1 to 3 run (step size 0.026 to 0.045, acceptance 0.94 to 0.97); seed 4 collapses |
| 0.05 | 1044 | seeds 1 and 4 run (step size 0.029 and 0.040, acceptance 0.98 and 0.96) |
| 0.1 | 1036 | one chain of 150 iterations ran |

**Run time.** One chain of 200 burn-in iterations and 50 recorded samples took 174 s to 239 s on a laptop with `fixedWidthTol` 0.05, including about 60 s of setup (LP start and centring).

**Mixing at 0.05** (4 chains, seeds 1 to 4, 200 burn-in iterations and 400 recorded samples each, 2650 free coordinates, laptop):

| Chain | Time (s) | Step size | Acceptance | Failed solves |
| --- | --- | --- | --- | --- |
| 1 | 411 | 0.029 | 0.93 | 0.020 |
| 2 | 334 | 0.010 | 1.00 | 0.000 |
| 3 | 356 | 0.046 | 0.54 | 0.393 |
| 4 | 466 | 0.040 | 0.97 | 0.000 |

* The step size tuned during burn-in differs by a factor of 4.6 between seeds, and the failure rate after burn-in ranges from 0 to 0.39 against a target of 0.005. Failed solves bias the chain narrow (see the pitfalls), so chain 3 is not valid and chain 1 is doubtful. The frozen step size is too large for some chains, and too small for chain 2.
* Effective sample size over the 1600 draws: minimum 4, 5th percentile 28, median 60 (about 4 % of the draws). Per CPU second (1567 s including setup) the minimum is 0.003 and the median 0.038.
* Split R-hat: maximum 2.58, median 1.18; 2094 of 2650 coordinates are above 1.1. The chains of 400 samples are too short and too correlated to agree.
* Against the 370 reference samples: the median difference of the means is 0.16 reference standard deviations (95th percentile 0.52, maximum 1.67), and the median ratio of standard deviations is 0.95 (5th percentile 0.74, 95th percentile 1.27). The reference sample is itself small, so this does not separate sampler differences from noise.

The sampler runs on yeast-GEM but does not yet mix well, and the step-size tuning is not reliable at this scale. The earlier 4-chain run at 1e-3 is void, because chain 4 collapsed.

## Work packages

Every package gives chains of independent seeds; the array size is limited only by the cluster (64 at a time).

| No. | Goal | Method | Done when |
| --- | --- | --- | --- |
| 1 | Mixing of yeast-GEM at scale | 64 chains of 1000 samples at `fixedWidthTol` 0.05 (see "Running chains") and `aggregate_chains`; list the step size and failure rate of every chain | the distribution of tuned step size and failed-solve rate over 64 seeds, split R-hat, and effective sample size per CPU second recorded (baseline above: minimum 0.003, median 0.038) |
| 2 | Default of `fixedWidthTol` | repeat package 1 with 0.01, 0.02, 0.03, 0.05, 0.1 and a rule relative to the widest range (for example 2.5e-5 times the widest range, which gives 0.05 here) with 16 chains each | the smallest value with no collapsed chain and R-hat below 1.05, as a rule that does not depend on the units of the model |
| 3 | Agreement with the reference sampler | run PolytopeSamplerMatlab on the same problem with 16 independent seeds (compile its mex solver on the cluster with `compile_solver` in `code/solver`, or use the prebuilt files of the COBRA Toolbox copy), save samples as `s` and pass the file to `aggregate_chains` as `refFile` | median absolute mean difference below 0.2 standard deviations and the median ratio of standard deviations between 0.95 and 1.05 |
| 4 | Other models | Human-GEM, an enzyme-constrained model, iML1515 or similar, each with 8 chains | per model: dimensions, time per iteration, step size, collapsed chains, R-hat; failures are recorded with the message |
| 5 | Sampler settings | steps per trajectory (8, 16, 32; edit `nSteps` in `sampleCRHMC.m`), failure target (`targetFail`), `nSketch` 0 and 32, with 16 chains each on yeast-GEM | effective sample size per CPU second for each setting, and the bias of `nSketch` (standard deviation ratio against the exact setting) |
| 6 | Uniformity check against hit-and-run | CHRR (`randomSampling(model, n, 'method', 'chrr')`) with the same settings on a smaller model such as iML1515 | marginals agree (two-sample Kolmogorov-Smirnov distance below 0.05 for the median coordinate) |

Packages 1 and 2 come first; the others depend on their outcome. Package 3 is the check that the sampler is correct at genome scale. The chains of one package finish in about 20 minutes each (1200 iterations at about 0.5 s).

## Running chains

Set up once (the cluster needs MATLAB R2024b or later, Gurobi with its MATLAB interface, and the repositories):

```bash
git clone https://github.com/CompMetEng/RAVEN.git && cd RAVEN && git checkout feat/crhmc-sampling
git clone https://github.com/SysBioChalmers/yeast-GEM.git
export RAVEN_PATH=$PWD
export GUROBI_MATLAB=$GUROBI_HOME/matlab
export MODEL_FILE=$PWD/../yeast-GEM/model/yeast-GEM.yml
export FVA_FILE=$PWD/results/yeast_fva.mat
mkdir -p results
matlab -batch "addpath('$RAVEN_PATH/docs/crhmc_hpc'); prepare_fva('$MODEL_FILE','$FVA_FILE')"
```

Run the chains and aggregate:

```bash
OUT_DIR=results/run1 FIXED_WIDTH_TOL=0.05 N_SAMPLES=1000 N_BURNIN=200 sbatch --array=1-64 docs/crhmc_hpc/submit_chains.sbatch
matlab -batch "addpath('$RAVEN_PATH/docs/crhmc_hpc'); aggregate_chains('results/run1', '$FVA_FILE', 0.05)"
```

| File in `docs/crhmc_hpc/` | Purpose |
| --- | --- |
| `prepare_fva.m` | flux variability analysis, saved once and shared by all chains |
| `run_chain.m` | one chain; output `chain_<id>.mat` (samples in single precision, `info`, seconds); failures write `failed_<id>.txt` |
| `aggregate_chains.m` | effective sample size (Geyer initial positive sequence), split R-hat over the chains, optional comparison with a reference sample, and `summary_<tag>.csv` |
| `submit_chains.sbatch` | SLURM job array; adapt partition, account and module lines |
| `setup_paths.m`, `load_model.m` | path and model helpers |

The scripts in `docs/crhmc_hpc/` have not been run yet. Run `prepare_fva` and one chain on the cluster first, correct any error, and compare the step size (about 0.03 to 0.04) and acceptance (about 0.96 to 0.98) of that chain with the figures above.

## Code work that the cluster does not speed up

Remaining items of the plan, each of which needs a single chain to run faster or more robustly and therefore a developer:

1. Replace the flux variability analysis (96 s on yeast-GEM) by interior-point detection of fixed reactions, as PolytopeSamplerMatlab does.
2. Fewer solves per integrator step (Anderson acceleration of the momentum and position iterations). Profiling on the textbook model: 29 small solves per step are one third of the time.
3. One implicit step per iteration with persistent momentum, as in the reference; revalidate on the toy polytope (mean 2.862, standard deviation 1.681, correlation -0.119 for `R1`, `R2`).
4. A dynamic regulariser, dynamic weights and a stall reset, as in the reference.
5. A relative rule for `fixedWidthTol` as the default (result of package 2).
6. A reliable step-size rule. The burn-in tuning ends with failure rates from 0 to 0.39 across seeds. Candidates: keep adapting during sampling with a rule that satisfies the reversibility needs (adapt only in burn-in, but over a longer burn-in), freeze at a lower quantile of the second half instead of its mean, or restart a chain whose measured failure rate after burn-in exceeds twice the target. Package 5 supplies the data.

## Python port

raven-toolbox has the first version of the algorithm. It lacks the pair-product assembly of `M`, one factorisation per step, the tuning on non-converged solves, the start point from fixed values at one LP point with Newton centring and residual repair, `eps0`, the precomputed bounds argument and the collapse error. Port these after the MATLAB defaults are settled; its tests (`tests/test_analysis_flux_sampling.py`) pass with 34 tests.

## Pitfalls

* A failed implicit solve rejects a trajectory whose reverse could have succeeded, which biases the chain narrow. The tuning therefore targets almost no non-converged solves instead of an acceptance rate.
* Sketched leverage scores (`nSketch` above 0) give an approximate gradient and a biased chain (on the textbook model the standard deviation came out about 10 % too narrow with 8 probes).
* The Newton centring cannot reach a primal residual below about 1e-5 because `M` is only accurate to its conditioning; the code stops at a Newton decrement of 1e-2 and then repairs `A*x = b` with weighted projections.
* Midpoints of the ranges of fixed reactions are not consistent with each other at solver accuracy; all fixed reactions take the values of one LP point.
* Two MATLAB sessions on one machine distort timings; on the cluster give each chain its own cores.
