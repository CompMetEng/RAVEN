# Changelog

## Unreleased

### Breaking changes

* Replace `loadDeltaGCSV` and `saveDeltaGCSV` with `loadDeltaG` and `saveDeltaG` (was: CSV files, options `metCsv`, `rxnCsv`) (#32)
* Remove the option `onlyLastReactionForPseudo` of `assignSBOterms` (#34)
* Change the default `method` of `randomSampling` to `'crhmc'` (was: `'achr'`; `'achr'` runs with a warning if the solver is missing) (#47)
* Change `solveLP`: an unbounded problem returns `stat` 0, `f` `Inf` and a feasible `x` with every solver (was: `stat` -1 and "infeasible" with Gurobi and GLPK)
* Change reversibility: `convertToIrrev`, `getMinNrFluxes`, `solveLP` with `minFlux`, `haveFlux` and the INIT functions treat a reaction with a negative lower bound as reversible (was: only `model.rev`)
* Change the reverse copies of `convertToIrrev`: they have the opposite objective coefficient (was: 0)
* Change `checkModelStruct`: a field with another length than its ids is an error, which also stops the export functions
* Change `replaceMets`: names that differ only in case are different metabolites
* Change `getBiomassFractions`: the metabolite `proton_met` does not count in the fractions (was: each balancing proton lowered the RNA and DNA fractions by 17 g/mol)
* Change `metabolite_mass`: with `mass_strategy` `'grams'` it marks a metabolite whose stoichiometry is in mmol/gDW (was: ignored)
* Remove `gapFillSwiftCore`, the option `variant` of `gapFillFastLP` and the algorithm `'swiftLP'` of `fillGaps`; use `'fastLP'`
* Change `randomSampling` with `'randomObjective'`: every sample has its own random stream, so a seed gives other samples than before
* Stop with a list of the valid names when an option name is misspelled (was: all options were read by position)
* Change the meaning of an empty selection: `[]` or no argument selects all, an empty cell array or mask selects none, in `addExchangeRxns`, `addTransport`, `copyToComps`, `setExchangeBounds`, `constructEquations`, `convertToIrrev`, `haveFlux`, `getAllowedBounds`, `canExchange`, `getElementalBalance` and `getMinNrFluxes` (was: all)
* Change the default of `overwrite` in `addRavenToUserPath` to false; other lines of an existing `startup.m` are kept (was: the file was replaced)
* Change the solver that is used when none is selected: Gurobi if it works, otherwise HiGHS, for the session only (was: HiGHS, which was stored, so that `checkRaven` kept it although Gurobi worked)
* Refuse decimal commas and missing weights in the tables of `loadFluxData` and `readLipidConfig`
* Change the default `minScoreRatioG` of `getKEGGModelForOrganism` to 1, so that a gene keeps its best KO (was: 0.9)
* Compare expression with 1 TPM in `ftINIT` and `scoreModel` when `threshold` is not given, the standard for ftINIT (was: the mean of each gene over all samples); `getINITModel` keeps the mean
* Use the order of `models` in `getModelFromHomology` when `preferredOrder` is not given, so that a gene gives reactions from one template; `'preferredOrder','all'` combines all templates (was: the default)

### Changes

* New: `sampleCRHMC` and the method `'crhmc'` of `randomSampling` sample the flux space with CRHMC (#47)
* Change the default `thinning` of `sampleACHR` to 1000 (was: 100) and `maxTime` of `sampleCRHMC` to 8 hours (was: 1 hour)
* Fix `sampleCRHMC`: blocked reactions stay fixed when a loss of flux range is an error of the solver (was: all were freed and `info.fixedRxns` was empty)
* New: `downloadPolytopeSolver` fetches the compiled solver of `sampleCRHMC` from toolbox-assets (#47)
* Add the option `verifyEnds` and the output `nSolved` to `getAllowedBounds` (#47)
* Assign SBO:0000243 (Gene) to genes in `assignSBOterms` (#34)
* Fix the shape of `S` in `readYAMLmodel` and the reading of `- key: value` in `parseYAML` (#40)
* New: `slimer`, `unslimer`, `chainBalance` and `balanceChainAbundance` for SLIME lipid models (#40)
* New: `checkLipidConfig` lists the ids of a lipid config that do not fit the pooled model
* Add the biomass fields `metabolite_name`, `scale_with` and `metabolite_mass` (#35, #39)
* New: `setRavenSolver('highs')` and downloads of the GLPK, SCIP and HiGHS interfaces (#42, #44)
* Change `downloadRavenBinaries`: it also downloads the solver interfaces, libSBML and the polytope solver (`downloadRavenSolver` is removed), for the architecture of the installation; without input it downloads HiGHS, libSBML and the polytope solver, with `'full'` every item; files go to a folder of the MATLAB preferences if `src/external` is not writable; a failed item gives a warning instead of an error unless `errorOnFailure` is set
* Change `checkRaven`: it downloads HiGHS, libSBML and the polytope solver for the architecture, tests them and warns with the ways to get them if that fails; `checkRaven(false,'full')` downloads all binaries; the solver preference is the stored solver, Gurobi, HiGHS, GLPK, SCIP, COBRA (was: stored, Gurobi, GLPK, SCIP, COBRA, with `checkBinaries` true or false)
* Change the GLPK interface: it is downloaded with `downloadRavenBinaries` when `setRavenSolver('glpk')` or `optimizeProb` needs it, and is no longer shipped; `optimizeProb` uses HiGHS when no solver is stored (was: an error)
* Add the option `persist` to `setRavenSolver`: `'persist', false` selects a solver for the current MATLAB session and leaves the stored preference unchanged
* Fix `checkRaven` reporting the last solver that it tested as the stored solver, and let it test GLPK and SCIP only when their interfaces are present or the check is `'full'`
* Download libSBML in `importModel`, `exportModel` and `exportForGit` when it is not present (was: an error)
* Download the interface of the stored solver (HiGHS, GLPK or SCIP) when it is not on the MATLAB path; for Gurobi, `optimizeProb` stops with a message that names `checkRaven` and `setRavenSolver`
* Fix `getBlast`, `getDiamond` and `getKEGGModelForOrganism` not finding their executables when these were downloaded to another folder than `src/external`, for example with a read-only installation
* Fix incomplete files when several MATLAB processes download the same binary at the same time
* New: BLAST+, DIAMOND and HMMER for macOS on Intel in `downloadRavenBinaries` (BLAST+ requires macOS 14 or later)
* Change `downloadRavenBinaries('full')`: it also downloads the KEGG data and, on Linux, the OpenMP polytope solver (items `'kegg'` and `'polytope-openmp'`)
* Attach two packages to a release: RAVEN-<version>-full.zip with the binaries of every platform and the KEGG data, for installations without network access, and RAVEN-<version>.mltbx, the MATLAB Add-On with the binaries of every platform
* Publish RAVEN 3 as a new MATLAB Add-On, `RAVEN Toolbox`; MATLAB does not update an installed Add-On of RAVEN 2 to it
* Change model import and export: they call the package `raven_sbml` (libSBML 5.22.0, downloaded into `src/external/libSBML`) instead of the shipped `TranslateSBML_RAVEN` and `OutputSBML_RAVEN`
* Download the SCIP interface on every platform in `setRavenSolver` (was: Windows only) (#42)
* Change the feasibility tolerances of `optimizeProb` for Gurobi, GLPK, HiGHS and SCIP (was: 1e-9, none for SCIP) (#45)
* New: `datasetMetrics` reports R2, mean relative error and fold error; `experimentDistance` returns them (#33)
* New: `findOtherRaven` lists the other RAVEN installations on the MATLAB path, such as RAVEN 2, with their folder and version
* Change `checkRaven`: with another RAVEN installation on the path, it ends with the version and folder of each and the commands to keep either RAVEN 3 or RAVEN 2 on the path, for a folder, an Add-On, `startup.m` and `MATLABPATH` (was: only an error, without the folder)
* Change `checkRaven`: it stops before it changes the path when the RAVEN folder also holds another RAVEN version (`RAVEN:mixedInstallation`)
* Fix `checkRaven` reporting `Pass` when MATLAB cannot save the path; it names `addRavenToUserPath` instead
* Fix the version comparison of `checkRaven`: a pre-release is older than its release, and 3.1.0 is newer than 3.0.5
* Fix the installation type of `checkRaven` for a ZIP installation next to the Add-On of another version, and let it run in MATLAB without Java
* Change `checkFunctionUniqueness`: the error for several RAVEN versions names their folders and versions and has the identifier `RAVEN:multipleVersions`
* Add the argument `folder` to `removeRavenFromPath`: it removes only that installation from the path
* Change `removeRavenFromPath`: it prints what it removes, warns when the path cannot be saved, and without `folder` stops only if the running version is an Add-On (was: any RAVEN Add-On)
* Change `findRAVENroot`: it uses its own location, and the preference `ravenPath` only if that is not in a RAVEN folder (was: the preference first, which RAVEN 2 also sets)

#### Models and gene rules

* New: `extendModelFields` appends entries to all fields of `ravenModelFields`, `S`, `rxnGeneMat` and `b`; `mapRuleGenes` replaces gene ids in rules
* Keep all fields in step in the functions that add, change, copy, merge, close, sort and split (was: fields such as `metNotes`, `rxnScores`, `equations`, `compOutside` or `geneFrom` were lost or shifted)
* Keep all digits of stoichiometric coefficients in `addRxns`, `changeRxns`, `addRxnsGenesMets` and `constructEquations` (was: 5 digits)
* Read gene rules with one parser, with brackets beside operators, uppercase operators and gene ids that differ only in case
* Fix `removeGenes` for nested rules: `(G1 or G2) and G3` without `G3` closes the reaction (was: the reaction stayed open)
* Fix `mergeModels` and `copyToComps` for metabolites that share a name and compartment (was: one overwrote the stoichiometry of the other)
* Fix `contractModel` for duplicates in opposite directions and for duplicates without gene rule or EC code
* Fix `sortModel` and `reverseRxns`: the bounds, objective and `rxnDeltaG` follow the direction
* Return `rev` as a number from `convertToIrrev` when the input is logical, as GECKO supplies it
* Fix `addTransport` to the source compartment, `replaceMets` with repeated metabolites and `addMets` overwriting supplied charges
* Fix `setParam` with missing reaction ids and `setExchangeBounds` with bounds beyond the present ones
* Fix the swapped uptake and secretion tables of `modelSummary`
* Keep existing boundary metabolites in `closeModel` (was: closing a model twice blocked all exchange)
* Fix `simplifyModel` with `deleteMinMax` deleting reactions with a trace flux (was: yeast-GEM could not grow afterwards, and the template of `prepINITModel` neither)
* Fix `removeBadRxns` removing balanced reactions with fractional coefficients

#### Simulation and solvers

* Fix GLPK returning solutions that violate bounds by up to 1e-3 (the presolver is off for linear programs)
* New: `getRavenSolver` returns the solver that RAVEN uses
* Pass `TimeLimit`, `MIPGap`, `MIPGapAbs`, `Seed` and the tolerances to every solver under its own names; SCIP has the time limit of 1000 s of the other solvers
* Use the solver of `setRavenSolver(..., 'persist', false)` also on parallel workers
* Fix `solveLP` returning an objective value of zero as negative zero (was: printed as `-0.0000`)
* Fix `getAllowedBounds` with a logical mask, `getEssentialRxns` with infinite bounds and `getMinimalMedium` leaving out trace nutrients
* Fix `runDynamicFBA`: substrates and products follow the biomass formed in the step (was: too large by the growth in the step)
* Fix `runSimpleOptKnock` reporting products that are only one of several equal outlets
* Fix `reporterMetabolites` for P-values of 0, `analyzeSampling` for fluxes that change direction, `traceFluxPath` in cycles and `getAllSubGraphs`
* Fix `runPhenotypePhasePlane` and `runRobustnessAnalysis` with an objective of several reactions
* Speed up `findGeneDeletions` (yeast-GEM: 127 s to 4 s), `haveFlux` (Human-GEM: 147 s to 8 s) and `checkProduction` (yeast-GEM: 160 s to 6 s)
* Fix `runDynamicFBA` without reactions to plot (was: an error after the calculation)

#### INIT, tasks and gap-filling

* Fix `parseHPA` for tissues with several samples (was: the levels of the samples were added, so that two high levels became low); this concerns skin, endometrium, stomach and soft tissue
* Fix ftINIT for merged reactions with a rounding residual (was: the stoichiometry of the merged reaction was lost)
* Keep the metabolites of the tasks in the model of `ftINIT`, and remove isolated loops with a negative score (was: every loop was kept)
* Open the exchange reactions while `prepINITModel` and `ftINIT` select reactions, and return the bounds of the template (was: reactions of nutrients outside the medium of the template were removed whatever their score)
* Accept templates with exchange metabolites in `prepINITModel` (was: all exchange was blocked)
* Fix `scoreModel` with a row vector as threshold, and refuse a tissue and cell type that do not occur together
* Fix `fitTasks` for metabolites that are in neither model and for tasks that change bounds
* Fix the gap-filling functions: use all templates, ignore the objective of the database, use reactions that run backwards, and return no unused metabolites and genes
* Fix `fillGaps` with `'reference'` on a growth medium: the bounds are widened to find blocked reactions (was: a reaction with a largest flux below 1 counted as blocked, and the problem was often infeasible)
* Fix `gapFillFastLP`: a needed reaction with a small flux is added (was: left out below half of `epsilon`)
* Solve once more without the presolver of Gurobi in `getMinNrFluxes` when it calls a solvable problem infeasible (was: `fillGaps` returned no solution for some models)
* Fix the time limit of `ftINIT` with `proveAbsGap`: the longest limit of the step applies (was: the limit of its first run, 5 s in the last step)
* Use a `prodWeight` of 5 in `ftINITInternalAlg` when none is given, as `ftINIT` does (was: 0.5)

#### Files and conversion

* Fix `exportModel` for models with several objective reactions (was: reactions were overwritten or MATLAB stopped)
* Fix `exportModel` and `exportForGit` without the libSBML files: they stop with `RAVEN:missingBinary` before a file is written, and `exportForGit` writes the formats other than `xml` (was: MATLAB could not resolve a name of `raven_sbml`)
* Write `metFormulas` to SBML also for metabolites with an InChI, escape special characters in notes, and read minimisation objectives
* Fix `readYAMLmodel` and `writeYAMLmodel` for text with line breaks or colons and for compartments without name; warn about fields that a format cannot hold
* Read lists without indentation in `parseYAML`, and stop at lines that it cannot read (was: the rest of the file was left out)
* Fix gene rules, EC codes, several identifiers per entry, `b`, `csense` and `osenseStr` in `ravenCobraWrapper`
* Fix `editMiriam`, `loadDeltaG`, `exportForGit`, `addRavenToUserPath`, `removeRavenFromPath` and `checkFunctionUniqueness`, and accept paths that start with `~/`
* Speed up `writeYAMLmodel` (Human-GEM: 22 s to 3 s) and `ravenCobraWrapper` (both directions: 40 s to 2 s)
* Write `develop` as the version of RAVEN or GECKO without `version.txt` to `dependencies.txt` in `exportForGit` (was: `unknown`, or the version of a folder above the toolbox)

#### Reconstruction, curation and biomass

* Fix an endless loop of `guessComposition`, and formulas that it overwrote or gave the wrong sign
* Fix `getKEGGModelForOrganism` for prokaryote libraries, E-values of 0, supplied global models and gene annotation of domains
* Fix `getModelFromHomology` with `preferredOrder` and `onlyGenesInModels` for several templates
* Keep up to 500 hits per protein in `getDiamond` (was: 25)
* Fix `renameModelGenes` for new ids that are also old ids, shared symbols and numeric columns
* Fix the output of `predictLocalization`: scores, gene locations and field lengths belong to the returned model, and complexes stay together
* Read all locus names of a UniProt entry in `parseScores`
* Leave unmeasured values and the values -1000 and 1000 out of `datasetRmse`, `datasetMetrics` and `experimentDistance`
* Fix `simulateConditions` when a hook removes reactions, and `fitParameters` with infeasible steps or measured zeros
* Compare more than 10 models in `compareMultipleModels` without listing every combination, and compare single EC codes
* Fix `setLipidComposition` after a condition without a chain, and `chainBalance` for classes with free positions
* Read the text-mining files of COMPARTMENTS in `parseScores` (was: no scores, because the last column is a web address)
* Add the input `source` to `defaultCompartmentMap`; the map for `'compartments'` has no "cytoplasm", which ties proteins of organelles with the cytosol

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
