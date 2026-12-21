# Changelog

## Unreleased

### Breaking changes

* Replace `loadDeltaGCSV` and `saveDeltaGCSV` with `loadDeltaG` and `saveDeltaG` (was: CSV files, options `metCsv`, `rxnCsv`) (#32)
* Remove the option `onlyLastReactionForPseudo` of `assignSBOterms` (#34)
* Change the default `method` of `randomSampling` to `'crhmc'` (was: `'achr'`; `'achr'` runs with a warning if the solver is missing) (#47)

### Changes

* New: `sampleCRHMC` and the method `'crhmc'` of `randomSampling` sample the flux space with CRHMC (#47)
* New: `downloadPolytopeSolver` fetches the compiled solver of `sampleCRHMC` from toolbox-assets (#47)
* Add the option `verifyEnds` and the output `nSolved` to `getAllowedBounds` (#47)
* Assign SBO:0000243 (Gene) to genes in `assignSBOterms` (#34)
* Fix the shape of `S` in `readYAMLmodel` and the reading of `- key: value` in `parseYAML` (#40)
* New: `slimer`, `unslimer`, `chainBalance` and `balanceChainAbundance` for SLIME lipid models (#40)
* Add the biomass fields `metabolite_name`, `scale_with` and `metabolite_mass` (#35, #39)
* New: `setRavenSolver('highs')` and downloads of the GLPK, SCIP and HiGHS interfaces (#42, #44)
* Change `downloadRavenBinaries`: it also downloads the solver interfaces, libSBML and the polytope solver (`downloadRavenSolver` is removed), for the architecture of the installation; without input it downloads HiGHS, libSBML and the polytope solver, with `'full'` every item; files go to a folder of the MATLAB preferences if `src/external` is not writable; a failed item gives a warning instead of an error unless `errorOnFailure` is set
* Change `checkRaven`: it downloads HiGHS, libSBML and the polytope solver for the architecture, tests them and warns with the ways to get them if that fails; `checkRaven(false,'full')` downloads all binaries; the solver preference is the stored solver, Gurobi, HiGHS, GLPK, SCIP, COBRA (was: stored, Gurobi, GLPK, SCIP, COBRA, with `checkBinaries` true or false)
* Change the GLPK interface: it is downloaded with `downloadRavenBinaries` when `setRavenSolver('glpk')` or `optimizeProb` needs it, and is no longer shipped; `optimizeProb` uses HiGHS when no solver is stored (was: an error)
* Add the option `persist` to `setRavenSolver`: `'persist', false` selects a solver for the current MATLAB session and leaves the stored preference unchanged
* Fix `checkRaven` reporting the last solver that it tested as the stored solver, and let it test GLPK and SCIP only when their interfaces are present or the check is `'full'`
* Make `optimizeProb` stop with a message that names `checkRaven` and `setRavenSolver` when the interface of the stored solver is not on the MATLAB path
* New: BLAST+, DIAMOND and HMMER for macOS on Intel in `downloadRavenBinaries` (BLAST+ requires macOS 14 or later)
* Change `downloadRavenBinaries('full')`: it also downloads the KEGG data and, on Linux, the OpenMP polytope solver (items `'kegg'` and `'polytope-openmp'`)
* Change the release workflow: it creates the release as a draft and attaches RAVEN-<tag>-full.zip (binaries of every platform and the KEGG data) and RAVEN-<tag>.mltbx (binaries of every platform); the release is published by hand afterwards
* Change model import and export: they call the package `raven_sbml` (libSBML 5.22.0, downloaded into `src/external/libSBML`) instead of the shipped `TranslateSBML_RAVEN` and `OutputSBML_RAVEN`
* Download the SCIP interface on every platform in `setRavenSolver` (was: Windows only) (#42)
* Change the feasibility tolerances of `optimizeProb` for Gurobi, GLPK, HiGHS and SCIP (was: 1e-9, none for SCIP) (#45)
* New: `datasetMetrics` reports R2, mean relative error and fold error; `experimentDistance` returns them (#33)

## 3.0.0b3 (2026-11-22)

Third beta toward 3.0, relative to 3.0.0b2. It adds the `experiments/` folder and `getGAM`, and aligns `getModelFromHomology` with raven-toolbox.

### Breaking changes

* Change the handling of genes mapped by an earlier model and of complexes in `getModelFromHomology` (was: the gene or whole reaction was removed)

### Changes

* New: the `experiments/` folder scores a model against measured growth rates and exchange fluxes
* New: `loadFluxData`, `loadExperimentData` and `simulateConditions` read experiment data and simulate conditions
* New: `computeCarbonWeights`, `datasetRmse`, `experimentDistance` and `applyFluxDataConstraints` score a model
* New: `getGAM` returns the GAM; `setGAM` has the option `keepOffsetsOf`
* Fix the removal of placeholder genes of isozymes in `getModelFromHomology` (was: removed beside any `or`)
* Use the `kegg120` release of `toolbox-assets` and the manifest `manifest-v5` in `fetchToolboxAsset`

## 3.0.0b2 (2026-11-01)

Second beta toward 3.0, relative to 3.0.0b1.

### Breaking changes

* Change the folder layout; code that adds RAVEN folders to the path or addresses binaries by path needs the new paths
* Replace `fetchRavenDataAsset` with `fetchToolboxAsset`
* Return `[addedRxns, newModel, exitFlag]` from `gapFillMILP` and remove its `weights` option
* Keep the reaction directions in `sortModel` unless `sortReversible` is set (was: sorted by default)
* Refuse a binary `.xls` file in `parseTaskList`
* Raise errors in `gapReport`, `scaleBiomassFraction`, `getModelFromHomology` and `getIndexes` for cases accepted before

### Repository layout and downloads

* Move the MATLAB code to `src/`, the tests to `tests/` and the help pages to `docs/html/`
* Move `parseHPA`, `parseHPArna` and `scoreModel` to `INIT/`; merge `tOmics.m` into `tINIT.m`
* Download assets from `CompMetEng/toolbox-assets` with `fetchToolboxAsset` (was: raven-data)
* Verify the manifest in `fetchToolboxAsset` and warn for unlisted assets
* Point the repository, documentation and version-check links to `CompMetEng`

### I/O

* Fix the reading and writing of `enzymes` entries in `readYAMLmodel` and `writeYAMLmodel`
* Fix the reading of notes maps, folded scalars and `model.subSystems` in `readYAMLmodel`
* Fix the quoting and number format in `writeYAMLmodel`
* Raise `RAVEN:notMainBranch` in `exportForGit` outside `main` or `master`
* Fix the txt table, output folder and flag validation in `exportForGit`

### Manipulation

* Change the choice of the merged copy in `mergeCompartments` (was: the first copy in model order)
* Fix `simplifyModel` and `prepINITModel` for models without reversible reactions

### Gap-filling and queries

* Raise `RAVEN:badInput` in `gapFillTopological` and `getIndexes` for invalid input (was: other errors)
* Return only excretion reactions in `checkProduction` with `checkNeededForProduction`
* Return one element per gene pair in `grRatioMuts` of `findGeneDeletions` (was: twice as many)

### Curation

* Read the table in `renameModelGenes` with a file path as `geneTable` (was: error)
* Change the table handling in `curateModelFromTables`: any header order, `overwriteWithEmpty`, `metNotes` and `rxnReferences` written
* Add the options `complexPolicy`, `keepGeneFree` and `preserveNotes` to `getModelFromHomology`
* Fix the handling of gene lists, rules and template data in `getModelFromHomology`
* New: `hitsFromSuppOrth` and `runSuppOrth` read and run `suppOrth`
* Change the checks of `scaleBiomassFraction`, `setGAM` and `scaleBiomassPseudoreaction`; add `targetTotal`
* Change `gapFillMILP` to add database reactions only and replace infinite bounds by `bigM`
* Fix `generateNewIds`, `replaceMets`, `addIdentifierPrefix`, `getKEGGModelForOrganism` and `prepINITModel`
* Change `gapReport` to report for every model and stop with `RAVEN:infeasibleModel`

### Context-specific models (ftINIT / tINIT)

* Change the tie resolution of `ftINIT` with `resolveTies`: fluxes, phases and time limits
* Add the optional arguments `rankKeys` and `pinFluxes` to `ftINITInternalAlg`
* Change the numbering and `reversedRxns` of `mergeLinear`

### Solvers

* Return `res.hitTimeLimit` from `optimizeProb` for every solver and raise a time-limit error in `runINIT` and `ftINITInternalAlg`
* Change the exit codes of `getMinNrFluxes` at the time limit (was: 1 with Gurobi)
* Solve MILPs with the bundled GLPK and the GLPK of the COBRA Toolbox, with a `RAVEN:glpkMILP` warning (was: refused)

### Analysis and tasks

* Change the background of `reporterMetabolites` to the population standard deviation (was: sample)
* Fix `sampleChebyshevCenter` and `sampleACHR` so that `randomSampling` works with Gurobi and keeps `S*v = 0`
* Return all reactions as blocked in `haveFlux` when the simplification removes every reaction
* Change the reading of task files in `parseTaskList`: booleans, empty bounds, default bounds and comment rows
* Warn in `checkTasks` when a task metabolite matches several model metabolites
* Fix the gene removal in `removeLowScoreGenes` and `ftINIT`

### Documentation

* Rewrite the help blocks of 176 files in impersonal, present-tense wording with British spelling
* Correct help statements that differed from the code

## 3.0.0b1 (2026-09-07)

First beta toward 3.0, relative to RAVEN 2.9.3. It reorganises the code, drops toolbox dependencies and adds functions from `raven-toolbox`.

### Repository and tooling

* Reorganise the flat layout into functional folders such as `analysis/`, `io/` and `solver/`
* Reformat function help blocks to NumPy-style docstrings
* Allow positional or named function arguments via `parseRAVENargs`
* Remove the Statistics, Bioinformatics, Text Analytics and Optimization Toolbox dependencies
* Replace all `dispEM` calls with `warning()` and `error()`
* New: `ravenList` and `progressReport` format lists and report progress
* Replace `checkInstallation` with `checkRaven`
* Remove poorly performing visualisation functions

### Reconstruction (KEGG and homology)

* Fetch the KEGG HMM libraries and external binaries on demand from `raven-data`
* Update the KEGG artifact set from 116 to 118 and recalibrate the default HMM cutoffs
* Remove MetaCyc reconstruction, which gave many false positive annotations
* Change `minLen` and the GPR cleanup in `getModelFromHomology`
* New: `assignCompartments` assigns compartments with a MILP (WIP)

### Curation

* New: `getGeneData`, `downloadGenomeData` and `processProteinFastaFile` provide genome data for homology-based reconstruction
* Add a `UniProt` column to `getGeneData` and fix a crash on a `Parent` without gene
* Fix the missing metabolite-support check in `curateModelFromTables`

### I/O

* Remove import of pre-L3V1/FBCv2 SBML and remove `importExcelModel`
* New: `model.ec` export to Excel; replace Apache POI with an OOXML writer
* Change the YAML format to align with cobrapy and raven-toolbox, and fix several import and export bugs
* Support `rxnDeltaG` and `metDeltaG` in SBML

### Manipulation

* Fix gene ids, the `metsBy` keyword and defaults in `addRxns` and `addTransport`
* Fix the warning, `compMiriams` and duplicates in `mergeCompartments` and `mergeModels`
* Fix `convertToIrrev`, `setExchangeBounds`, `closeModel`, `replaceMets`, `permuteModel` and `simplifyModel`
* Make `deleteUnusedGenes` a thin wrapper over `removeReactions`; fix `removeLowScoreGenes`

### Queries

* Add an issues output to `checkModelStruct` and fix its handling of `and`/`or` in grRules
* Make `findPotentialErrors` public and parse grRules into a tree, which also fixes `removeGenes` and `expandModel`
* Fix `getExchangeRxns`, `getIndexes`, `getElementalBalance`, `constructS` and `parseFormulas`
* Rewrite `findDuplicateRxns` in O(n log n)

### Gap-filling

* New: `gapFillFastCore`, `gapFillSwiftCore`, `gapFillMILP` and `gapFillTopological` alongside `fillGaps`
* Merge `makeSomething` and `consumeSomething` into `findLeakMetabolite`

### Context-specific models (ftINIT / tINIT)

* Deprecate `getINITModel` and `runINIT` in favour of `ftINIT`
* Add per-reaction big-M, essential-reaction clamping and tree-based gene removal to `ftINIT` and `runINIT`
* New: `resolveTies` and `proveAbsGap` in `ftINIT` for deterministic MILP tie-breaking
* Fix several crashes and wrong results in `ftINIT`, `ftINITInternalAlg`, `getMinNrFluxes` and `sortReactionOrder`
* Edit the reference model in place in `ftINIT` task gap-filling (was: a copy)
* Parallelise the task loop of `checkTasks` with `parfor`

### Analysis and flux sampling

* New: FSEOF target selection, `modelSummary`, `walkFluxes`, `traceFluxPath`, `compareFluxes` and `diffModels`
* New: `getMinimalMedium` finds a minimal medium with a MILP
* Add the CHRR and ACHR samplers, a seed and an FVA-based `goodRxns` selection to `randomSampling`
* Add an exact background correction to `reporterMetabolites` and fix the sign in `getFluxZ`
* Fold `compareRxnsGenesMetsComps` into `compareMultipleModels`

### Biomass and localization

* Fix `fitParameters` and `guessComposition`
* Remove the WoLF PSORT loader and add DeepLoc2, MULocDeep, COMPARTMENTS and UniProt (WIP)

### Solvers

* Fix the SCIP translation, the Gurobi results and the MILP guard in `optimizeProb`
