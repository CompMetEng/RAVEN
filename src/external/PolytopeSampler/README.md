# PolytopeSampler

Modified copy of the MATLAB package [PolytopeSamplerMatlab](https://github.com/ConstrainedSampler/PolytopeSamplerMatlab) (commit f85505c, 5 October 2024) by Yunbum Kook, Yin Tat Lee, Ruoqi Shen, Santosh Vempala, Hongyu Chen and colleagues, licensed under the GNU General Public License v3 (see `LICENSE`). It implements constrained Riemannian Hamiltonian Monte Carlo (Kook, Lee, Shen and Vempala 2022, arXiv:2202.01908; Chen et al. 2023).

RAVEN uses it through `sampleCRHMC` and `randomSampling(model, n, 'method', 'crhmc')`. The package sits in `resources/` so that MATLAB's `genpath` does not put its generic function names (`sample`, `integrate`, ...) on the user's path; `sampleCRHMC` adds it for the duration of a call.

- `resources/code`: the MATLAB code of the sampler, with the changes listed below. The C++ source of the solver is not in this repository: it is in [toolbox-assets](https://github.com/CompMetEng/toolbox-assets) (`third_party/PolytopeSamplerMatlab`, the patch and C interface in `polytope-solver`), where the bundles are built from it.
- `resources/bin`: not in the repository. The compiled mex solver is downloaded on first use from the [toolbox-assets](https://github.com/CompMetEng/toolbox-assets) repository (`downloadPolytopeSolver`), into `resources/bin/serial` or `resources/bin/openmp`; if the RAVEN folder cannot be written, into a folder of the MATLAB preferences or the temporary folder. The sampler has no MATLAB version of this solver. `sampleCRHMC` stops with an error that names the cause if there is no bundle for the platform (Linux on ARM), the download fails, or the files cannot be loaded; it does not compile the solver by itself. The compiler of a build needs a `libstdc++` that MATLAB can load at run time: with MATLAB R2024b, files built with g++ 11 loaded, and files built with g++ 14 did not (`GLIBCXX_3.4.32 not found`). The environment variable `RAVEN_POLYTOPE_SOLVER_DIR` points to a folder with the bundles to use instead of the download.

## Solver builds

- `serial`: Linux, macOS and Windows. The Linux files are built from the source in toolbox-assets (g++ 14 in a glibc 2.28 container with libstdc++ and libgcc linked statically, `-O2 -mavx2 -mfma`, and a build without AVX2 for old processors). The macOS and Windows files are built from the same source on those platforms (Visual C++ on Windows, Apple Clang on macOS; on Intel macOS the files with the AVX2 names are built without AVX2 instructions, and on Apple silicon the lanes are plain C++ arrays, extension `.mexmaca64`).
- `openmp`: Linux x86_64. The lanes of the solver that run in double-double precision run in parallel threads (OpenMP, with libgomp at run time). It gives the same numbers as `serial`, bit by bit. The Linux files need glibc 2.25 or newer (the highest symbol version of the files; they are built in a glibc 2.28 container) and libgomp.so.1, and were tested with MATLAB R2024b.

The toolbox-assets bundles contain the GPL licence text and a note on where the source is.

The random sketch of the leverage scores is seeded per lane (`seed + lane`, see below) in all builds, so a seed selects the same random numbers on every platform; the samples can still differ in the last bits between compilers and processors. Without a seed, `sample` draws one from the clock and the process id (not from the global random stream).

## Changes to the upstream code

The upstream code is GPL v3, and the changes are stated here as the licence requires. All changes were made on 17 December 2026 by the RAVEN maintainers.

The changes to the C++ code of the solver (`PackedChol.h`, `PackedChol.cpp`, `FloatArray.h`: OpenMP lanes, a seed for each lane, no AVX header on Apple silicon) are stated with the patch in `polytope-solver/README.md` of [toolbox-assets](https://github.com/CompMetEng/toolbox-assets).

`code` (MATLAB):
- `default_options.m`: `presolve.ipmDistanceTol` is 1e-12 (was 1e-8; with 1e-8 the presolve fixed reactions that carry flux, 170 on yeast-GEM). New option `threads` (default 1).
- `solver/MexSolver.m`, `Hamiltonian.m`: pass `opts.threads` to the solver (`MexSolver.setThreads`); a solver without thread control ignores it.
- `diagnostics/rhat.m`: the split R-hat of Gelman et al. (Bayesian Data Analysis, 3rd edition, section 11.4) over all chains, each cut in two halves (chains of fewer than 4 draws are left out, all others are cut to the length of the shortest). The upstream function was marked in its own comment as not a correct algorithm.
- `diagnostics/summary.m`: calls `rhat` with the number of draws of each chain.
- `diagnostics/check_output.m` (new): warns if the sampler stopped before the requested effective sample size and if the samples violate the constraints (checked in blocks of columns, with tolerances relative to each row).
- `sample.m`: without a seed, one is drawn from the clock and the process id instead of from the global random stream (which gave the same seed in every new MATLAB session); the output has `terminate`, `terminateReason`, `nDraws` (draws of each chain) and `ess` (effective sample size of each chain, the smallest over the coordinates of the reduced polytope), also with several workers; calls `check_output`; checks that the seed is a non-negative integer below 2^32; restores the caller's global random stream and its state on exit (the sampler uses a Threefry stream while it runs); the single-point domain returns the point in the original variables.
- `module/Sampler.m`, `module/DynamicStepSize.m`, `module/MemoryStorage.m`, `module/MixingTimeEstimator.m`: record why the sampler stopped (`terminateReason`) and the number of draws and the effective sample size of each chain; each worker draws from its own Threefry random substream of the seed (the upstream code seeded with `seed` combined with the worker index, so that different seeds and workers could give the same stream).
- `prepare/Polytope.m`: error for inconsistent equality constraints in the problem (a zero row with a non-zero right-hand side, or dependent rows that contradict the others; tolerance relative to each row; rows that the presolve adds later from approximate centres are not checked); a user-given centre is mapped to the reduced variables, keeps its coordinates and only the slack and split variables are moved to satisfy `A x = b` and checked to be inside the domain; warning for variables with a bound beyond 1e7 that are clipped; handles a right-hand side `b` that is empty and a domain without equality constraints; the centre is refined a few steps so that it meets `A x = b`, and the error `Polytope:Numerical` stops the sampler if the miss stays above 1e-3 of the size of the terms (a domain that is extremely thin in some directions, for which the draws would violate the equality constraints).
- `prepare/analytic_center.m`, `prepare/lewis_center.m`: handle a problem without equality constraints.

Removed and merged files (the number of files in `code` is 23 instead of 40):
- removed, as nothing calls them: `integrate.m` (the integration entry point), `gauss_legendre.m`, `diagnostics/distribution_test.m`, `solver/MatlabSolver.m`, `solver/MultiMatlabSolver.m`, `utils/timeit.m`, `module/ProgressBar.m` (the progress display; `randomSampling` has its own) and `solver/compile_solver.m` (the solver is not compiled in RAVEN; `sample.m` no longer calls it);
- merged into the file that uses them: `utils/blendv.m` (into `module/Sampler.m`), `utils/dblcmp.m`, `utils/spdiag.m` (inline) and `prepare/standardize_problem.m` with `utils/nonempty.m` (into `prepare/Polytope.m`), `utils/Setfield.m` (into `sample.m`), `solver/Solver.m` (callers use `MexSolver` directly) and `utils/TableDisplay.m` (the iteration table of the presolve log is written with `sprintf` in `prepare/analytic_center.m` and `prepare/lewis_center.m`).

Tests of these changes are in `tests/function_tests/tPolytopeSampler.m` and `tests/function_tests/tSampling.m`.
