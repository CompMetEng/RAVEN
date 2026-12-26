# Changelog

## Unreleased

### MetaNetX identifiers

* New: `assignMetaNetXIDs` chooses a MetaNetX entry for the metabolites and reactions of a model and compares it with the ids that the model has. It changes the model only with `write` (missing and deprecated ids) and `update` (ids that disagree). Metabolite ids of BiGG, SEED, MetaCyc or KEGG count as identifiers
* Add the option `reviewFile` to `assignMetaNetXIDs`: it writes an HTML page on which the open cases are decided and saved to a file
* Add the option `decisionFile` to `assignMetaNetXIDs`: it applies the saved decisions, as long as the formula or equation is the same as at the time of the decision
* Add the option `directions` to `assignMetaNetXIDs`: it also chooses an entry if the name and two other directions of evidence (identifiers, structure, reactions, enzymes or pathways) agree on it and none points to another entry (on by default). With `false` these entries are only proposed
* Add the field `modelChanges` to the report of `assignMetaNetXIDs`: it lists the decisions that are marked on the review page with "The model should change"
* New: `mapKEGGToModel` rewrites reactions with KEGG ids, for example from `getKEGGModelForOrganism`, with the metabolites of a model, and removes the reactions that the model has already
* Add the option `comp` to `mapKEGGToModel`: KEGG reactions keep their compartments if these match those of the model by id or name, as in the output of `predictLocalization`; `comp` pairs compartments that differ, or gives the compartment for reactions without compartment information
* Add the option `removeDuplicates` to `mapKEGGToModel`: `'auto'` compares a KEGG reaction with compartment information within its compartment, and one without in all compartments; `'comp'` and `'model'` apply one of the two to all reactions, and `'none'` removes none
* Add the column `missingGenes` to the reaction report of `mapKEGGToModel`: the genes of a duplicate KEGG reaction that the matching reactions of the model lack
* Add the option `reviewFile` to `mapKEGGToModel`: it writes an HTML page on which the KEGG metabolites with an uncertain match are paired with metabolites of the model
* Add the option `decisionFile` to `mapKEGGToModel`: it applies the pairs saved on that page. One file can hold the decisions of both functions
* New: `mapIDsViaMNXref` translates identifiers between databases with MNXref
* New: `loadMNXref` downloads the tables of one MNXref release (4.5 by default) from metanetx.org on first use and stores them as one file

### Fixes

* Close the other uptakes in `setExchangeBounds` when the exchange reactions are not all written in the same direction, as in an ecModel (was: `closeOthers` was set to false, with a printed warning) (#82)
* Keep the exchange reaction of `prot_pool` open in `setExchangeBounds` with `closeOthers`, unless the metabolite is selected

## 3.0.0 (2026-12-23)

First stable release of RAVEN 3. The entries list the changes since 3.0.0b3; [Upgrade from RAVEN 2](https://raven-docs.readthedocs.io/en/latest/raven3-migration.html) describes the changes since RAVEN 2.

### Breaking changes

* Use Gurobi if it works, and otherwise HiGHS, when no solver is selected (was: an error)
* Change the default method of `randomSampling` to `'crhmc'` (was: `'achr'`) (#47)
* Change the default `thinning` of `randomSampling` with `'achr'` to 1000 (was: 100)
* Give every sample of `randomSampling` with `'randomObjective'` its own random stream, so that a seed gives other samples
* Return `stat` 0 and `f` `Inf` from `solveLP` for an unbounded problem with every solver (was: `stat` -1 with Gurobi and GLPK)
* Treat a reaction with a negative lower bound as reversible in `solveLP` with `minFlux`, ftINIT and `convertToIrrev` (was: only `rev`)
* Give the reverse reactions of `convertToIrrev` the opposite objective coefficient (was: 0)
* Compare expression with 1 TPM in `ftINIT` and `scoreModel` when `threshold` is not given (was: the mean of each gene)
* Use the order of `models` in `getModelFromHomology` when `preferredOrder` is not given (was: all templates were combined)
* Change the default `minScoreRatioG` of `getKEGGModelForOrganism` to 1 (was: 0.9)
* Leave `proton_met` out of the fractions of `getBiomassFractions` (was: it lowered the RNA and DNA fractions)
* Select nothing with an empty cell array or mask in `addExchangeRxns`, `haveFlux` and related functions (was: everything)
* Stop with a list of the valid names when an option name is misspelled (was: all options were read by position)
* Report a field with another length than its ids as an error in `checkModelStruct`, which also stops the export functions
* Treat names that differ only in case as different metabolites in `replaceMets`
* Refuse decimal commas and missing weights in the tables of `loadFluxData`
* Keep the other lines of `startup.m` in `addRavenToUserPath` unless `overwrite` is true (was: the file was replaced)
* Replace `loadDeltaGCSV` and `saveDeltaGCSV` with `loadDeltaG` and `saveDeltaG`, which use tab-delimited files by default (#32)
* Remove the algorithm `'swiftLP'` of `fillGaps` and the option `variant` of `gapFillFastLP`
* Remove the option `onlyLastReactionForPseudo` of `assignSBOterms` (#34)

### Installation and binaries

* New: RAVEN 3 is the MATLAB Add-On `RAVEN Toolbox`, separate from the Add-On of RAVEN 2
* New: every release has a package with the binaries of all platforms and the KEGG data, for use without network access
* Download the solver interfaces, libSBML, the polytope solver and the KEGG data with `downloadRavenBinaries` (#49)
* Download and test HiGHS, libSBML and the polytope solver in `checkRaven`; `checkRaven(false,'full')` downloads all binaries (#49)
* Download a missing binary when a function needs it (#61)
* Add BLAST+, DIAMOND and HMMER for macOS on Intel (#49)
* Store downloads in a folder of the MATLAB preferences when the RAVEN folder cannot be written (#49)
* Fix incomplete files when several MATLAB processes download the same binary
* Report other RAVEN versions on the path in `checkRaven`, such as RAVEN 2, with the steps to keep one of them (#59, #62)
* Add the argument `folder` to `removeRavenFromPath`, to remove one installation from the path (#62)
* Fix `checkRaven` for a path that cannot be saved, the version comparison and the stored solver

### Simulation and solvers

* New: `sampleCRHMC` samples the flux space of large models with CRHMC, also as `randomSampling` with `'crhmc'` (#47)
* New: HiGHS as solver, `setRavenSolver('highs')` (#44)
* Add the option `persist` to `setRavenSolver`, to select a solver for the current session only (#49)
* Support SCIP on Linux and macOS (was: Windows only) (#42)
* Change the feasibility tolerance to 1e-8 for every solver (was: 1e-9, and none for SCIP) (#45)
* Pass the time limit, MIP gaps, seed and tolerances to every solver
* Fix GLPK solutions that violate bounds by up to 1e-3
* Fix `solveLP` returning an objective value of zero as negative zero (#68)
* Speed up `findGeneDeletions` and `haveFlux` (#51)
* Fix `runDynamicFBA`: substrates and products follow the biomass formed in the step (was: too large by its growth)
* Fix `getAllowedBounds` with a logical mask, `getEssentialRxns` with infinite bounds and trace nutrients in `getMinimalMedium`
* Fix `runPhenotypePhasePlane` and `runRobustnessAnalysis` with an objective of several reactions
* Fix `runSimpleOptKnock`, `reporterMetabolites`, `analyzeSampling` and `traceFluxPath` in special cases (#51)

### Models and gene rules

* Keep all digits of stoichiometric coefficients in `addRxns`, `changeRxns` and related functions (was: 5 digits)
* Accept gene rules with uppercase operators and gene ids that differ only in case
* Fix `removeGenes` for nested rules: `(G1 or G2) and G3` without `G3` closes the reaction
* Keep all annotation fields when parts of a model are added, copied, merged or sorted (was: some were lost or shifted) (#50)
* Fix `mergeModels` for metabolites that share a name and compartment (was: one overwrote the other) (#50)
* Fix `contractModel` for duplicate reactions in opposite directions
* Fix `simplifyModel` with `deleteMinMax` deleting reactions with a trace flux (#56)
* Fix `closeModel` blocking all exchange when it is used twice
* Fix `removeBadRxns` removing balanced reactions with fractional coefficients
* Fix the swapped uptake and secretion tables of `modelSummary`
* Fix `addTransport`, `replaceMets`, `addMets`, `setParam` and `setExchangeBounds` in special cases (#50)

### INIT, tasks and gap-filling

* Open the exchange reactions while `prepINITModel` and `ftINIT` select reactions (was: nutrients outside the medium were lost)
* Keep the metabolites of the tasks in the model of `ftINIT`, and remove isolated loops with a negative score
* Fix `ftINIT` for merged reactions with a rounding residual and for the time limit with `proveAbsGap`
* Fix `parseHPA` for tissues with several samples (was: two high levels became low)
* Fix `scoreModel` with a row vector as threshold, and refuse a tissue and cell type that do not occur together
* Fix `fitTasks` for metabolites that are in neither model and for tasks that change bounds
* Fix the gap-filling functions: use all templates, reversed reactions and reactions with a small flux (#52)
* Fix `fillGaps` with `'reference'` on a growth medium, and with Gurobi returning no solution for some models

### Files and conversion

* Fix `exportModel` for several objective reactions and for reactions with different numbers of subsystems (#38, #53)
* Write `metFormulas` to SBML also for metabolites with an InChI, and read minimisation objectives (#53)
* Fix `readYAMLmodel` and `writeYAMLmodel` for text with line breaks or colons and for compartments without name (#53)
* Read lists without indentation in condition files, and stop at lines that cannot be read (was: the rest was left out)
* Fix gene rules, EC codes, identifiers, `b`, `csense` and `osenseStr` in `ravenCobraWrapper` (#53)
* Speed up `writeYAMLmodel` and `ravenCobraWrapper` (#53)

### Reconstruction and curation

* Keep up to 500 hits per protein in `getDiamond` (was: 25)
* Fix `getKEGGModelForOrganism` for prokaryote libraries, E-values of 0 and supplied global models (#54)
* Fix `getModelFromHomology` with `preferredOrder` and `onlyGenesInModels` for several templates (#54)
* Fix the output of `predictLocalization`, and keep complexes together (#54)
* Read all locus names of a UniProt entry and the text-mining files of COMPARTMENTS in `parseScores`
* Fix an endless loop of `guessComposition`, and formulas that it overwrote or gave the wrong sign
* Fix `renameModelGenes` for new ids that are also old ids, shared symbols and numeric columns
* Assign SBO:0000243 (Gene) to genes in `assignSBOterms` (#34)
* Compare more than 10 models in `compareMultipleModels`, and compare single EC codes

### Biomass, lipids and experiments

* New: `slimer`, `unslimer`, `setLipidComposition` and related functions for SLIME lipid models (#40, #64)
* New: the biomass fields `metabolite_name`, `scale_with` and `metabolite_mass` (#35, #39)
* New: `datasetMetrics` reports R2, relative error and fold error, also in `experimentDistance` (#33)
* New: the key `copies` of a condition applies bounds to the copies of a reaction in an enzyme-constrained model (#36)
* Leave unmeasured values and the values -1000 and 1000 out of the scores of `experimentDistance`
* Fix `simulateConditions` when a hook removes reactions, and `fitParameters` with infeasible steps or measured zeros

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
