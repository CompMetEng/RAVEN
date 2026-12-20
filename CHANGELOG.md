# Changelog

## Unreleased

### Analysis

* New: `sampleCRHMC` and `randomSampling(model, n, 'method', 'crhmc')`, a CRHMC sampler (vendored PolytopeSampler) with no thinning or burn-in
* `sampleCRHMC` fixes reactions with a flux range below `minFluxWidth` (default 1e-6) before sampling, with ranges from `getAllowedBounds` or `fluxBounds`
* `sampleCRHMC` returns `nSamples` columns and an `info` struct with R-hat, effective sample size, stop reason, fixed reactions and `seed`
* `sampleCRHMC` options `seed`, `runParallel`, `nWorkers`, `maxTime`, `maxStep`, `threads`, `solverThreshold`, `solverBuild`, passed on by `randomSampling`
* `sampleCRHMC` option `fallback` (default true) repeats a numerically failing run with the thin coupled reactions fixed and warns (`RAVEN:sampling`)
* `sampleCRHMC` with `solverBuild` `'auto'` uses the serial solver if the OpenMP one does not load
* New: `downloadPolytopeSolver` fetches the compiled solver from toolbox-assets on first use; `RHMC_compile_all` builds it from source
* `getAllowedBounds` option `verifyEnds` and output `nSolved` skip the linear program of an end that already sits at the model bound

### Lipids

* `readLipidConfig` reads the `lipids:` section of a `config.yml` and the tables beside it, and `readLipidProfile` reads the `lipid_conversion:` section. `setLipidComposition` sets the lipid composition of a pooled model from the class and chain abundances of a condition, and `slimer` converts a pooled lipid model into the SLIME model: it finds the chain-specific reactions by balancing the acyl chains of each reaction, with the reactions that the balance leaves ambiguous decided in the exceptions table of the config (`'ambiguity','first'` takes the first expansion instead of stopping). `unslimer` converts a SLIME model into the pooled model and returns the lipid config that `slimer` needs to expand it again, and `writeLipidConfig` writes that config into a `config.yml` and its tables (the `lipids:` section is replaced in place and every string is written in double quotes). Converting the published SLIME model of yeast-GEM gives the same pooled model and config as raven-toolbox. They are the functions of the conversion between pooled and SLIME lipid models, after raven-toolbox's `lipids` package. The rows of `reactions.tsv` have a `participants` column with the chain configuration of every class and pool participant, which `unslimer` writes and `slimer` uses to give each expansion its row, so that the order of the rows no longer decides which expansion gets which id, name and gene rule (tables without the column are read as before, rows going to the expansions of their key in the order of the table). `unslimer` also reads the names `(16:0;18:1)` that `slimer` gives to an expansion without a row. Expansions without a row that share a chain key get a numbered suffix ranked by their participants, so `slimer` with `'ambiguity','first'` always returns a model with unique reaction ids. `unslimer` is meant to be run once: converting its result back with `slimer` reproduces the SLIME model only where the chain balance and the exceptions decide every expansion, and a SLIME model with indistinguishable reactions that no exception covers stops with an error that lists them. `unslimer` also takes a class or pool metabolite that `slimer` left in place for a skipped reaction as the metabolite of its compartment, so a partly expanded model converts without duplicates. `slimer` reports how far the chains supplied by the chain abundances are from the chains the class abundances need, and warns when they differ by more than 0.5 % (the SLIME model grows only when they agree within a few tenths of a percent); `chainBalance` returns both numbers, and `balanceChainAbundance` scales the chain abundances of a condition by one factor to the chains the classes need (the chain distribution stays as measured).

### Model I/O

* `readYAMLmodel` returns an `S` matrix with one row per metabolite and one column per reaction when the last metabolite or reaction of the file has no coefficients (was: `S` ended at the last row and column that had a coefficient, so it did not match `mets` and `rxns`).
* `parseYAML` reads a sequence of mappings written as `- key: value`, with the further keys of the item indented under the first one (was: the item was read as the text `key: value`).

### Annotation

* `assignSBOterms` assigns SBO:0000243 (Gene) to genes, unless `assignGenes` is false
* `assignSBOterms` assigns the pseudoreaction terms to every reaction; the option `onlyLastReactionForPseudo` is removed

### Biomass

* A biomass component can have the optional fields `metabolite_name` (the name of the metabolite its pseudoreaction produces, if it is not the component name) and `scale_with` (pseudoreactions that `scaleBiomassPseudoreaction`, and so `scaleBiomassFraction`, rescale by the same factor but that do not count in the mass fractions, such as the lipid chain next to the lipid backbone).
* The biomass layout struct can have the optional field `metabolite_mass` (a struct array of `id` and `mass` in g/mol). `getBiomassFractions`, and so `scaleBiomassFraction`, use it instead of the mass from the formula, for metabolites such as a lipid class with R groups, whose formula gives no mass.

### Solvers

* New: `downloadRavenSolver` downloads the MEX interface of GLPK, SCIP or HiGHS from toolbox-assets.
* `downloadRavenSolver` fetches the bundle of the current platform (Linux x86_64, macOS Apple silicon, macOS Intel or Windows x86_64) into `src/external/GLPKmex`, `src/external/scip` or `src/external/highs` when the compiled file for the MATLAB in use is missing, and verifies the checksum as `fetchToolboxAsset` does.
* `setRavenSolver('scip')` uses a SCIP interface on the MATLAB path and otherwise downloads the interface with `downloadRavenSolver` on every platform (was: the interface was downloaded on Windows only, from a RAVEN 2.8.6 release asset, and an error was raised on Linux and macOS).
* New: `setRavenSolver('highs')` selects HiGHS through the HiGHSMEX interface (`callhighs`), and `optimizeProb` solves LPs and MILPs with it. The interface on the MATLAB path is used; otherwise it is downloaded with `downloadRavenSolver`.
* `optimizeProb` with `highs` returns the same fields as with the other solvers (`stat`, `full`, `obj`, `dual`, `rcost` for LPs, `mipgap` for MILPs, `hitTimeLimit`). The duals and reduced costs have the signs that Gurobi returns.
* `optimizeProb` with `highs` translates the option names that RAVEN functions pass to every solver (`TimeLimit`, `MIPGap`, `Threads`, `OutputFlag`, `IntFeasTol`, `intTol`, `FeasibilityTol`, `OptimalityTol`) into HiGHS options, and ignores options that HiGHS does not have, including `Seed`: HiGHS keeps its own random seed, because the MILP time of HiGHS varies with the seed. Options with HiGHS names (for example `time_limit` and `random_seed`) are passed on.
* `optimizeProb` uses a feasibility tolerance of 1e-8 for Gurobi, GLPK and HiGHS (was: 1e-9, with which GLPK 5.0 stops with an error on yeast-GEM). The optimality tolerance stays at 1e-9. Values passed in `params` still replace them.
* `optimizeProb` with `scip` passes the feasibility tolerance (1e-8) and the dual feasibility tolerance (1e-9) to SCIP (was: no options, so SCIP used its own 1e-6 and 1e-7).

### Breaking changes

* `randomSampling` uses `'crhmc'` if no `method` is given (was: `'achr'`), and runs `'achr'` with a warning if the compiled solver is not available
* `loadDeltaG` and `saveDeltaG` replace `loadDeltaGCSV` and `saveDeltaGCSV`; tab-delimited, header `id`, `deltaG` (was: comma, `Var1`, `Var2`)
* `loadDeltaG` and `saveDeltaG` options `metFile` and `rxnFile` (were: `metCsv` and `rxnCsv`); `delimiter` sets the delimiter

### Experiments

* New: `datasetMetrics` reports R2, mean relative error and fold error of a simulation against one data set
* `experimentDistance` returns the metrics of each scored data set as a third output

## 3.0.0b3 (2026-11-22)

Third beta toward 3.0. The main changes are the `experiments/` folder, `getGAM` and the `keepOffsetsOf` option of `setGAM`, and a closer match of `getModelFromHomology` to raven-toolbox. Changes below are relative to 3.0.0b2.

### Breaking changes

* `getModelFromHomology` with `preferredOrder` treats a gene of a later model that maps to a new gene an earlier model already maps as a subunit without an ortholog, and `complexPolicy` decides what happens to it (was: the gene and every part of the rule that needs it were removed). For the rule `(a and b) or x` with `a` taken by an earlier model, `flag` gives `(OLD_MODELID_a and nb) or nx`, `keep` gives `nb or nx` and `drop` gives `nx`. A reaction that has genes, none of which keeps a mapping, is not included.
* `getModelFromHomology` with `complexPolicy` `drop` removes each complex that has a subunit without an ortholog, and removes the reaction only when no complex remains (was: the reaction was removed as soon as one subunit had no ortholog). For the rule `(A and B) or (C and D)` without an ortholog of `B`, the draft has the orthologs of `C` and `D`.

### Experiments

* New: the `experiments/` folder scores a model against measured growth rates and exchange fluxes.
* `loadFluxData` reads one flux file, with a `weight` column for the weight of each condition. A condition with weight 0 is left out of the simulation and the distance.
* `loadExperimentData` reads `fluxData.tsv`, `maxGrowth.tsv` and `zeroFlux.tsv` from a folder.
* `simulateConditions` fixes the uptake of each condition and solves the model. The anaerobic switch, the change of the protein content and the solver call are given as function handles. It solves each condition with the objective of the model and reads the growth rate from the flux of the biomass reaction, so the objective must be the maximisation of the growth. It warns once per call (`simulateConditions:objectiveNotGrowth`) if it is not, and raises `simulateConditions:missingReaction` when a reaction of the data, the zero-flux list or the biomass reaction is not in the model.
* `computeCarbonWeights` gives the carbon weight of each reaction. It reads the formulas with `parseFormulas` and gives the weight 1 to a formula with parentheses, an empty formula and a formula without carbon.
* `datasetRmse` combines the carbon-weighted errors of the conditions of one dataset into one value. It does not take the biomass reaction.
* `experimentDistance` combines the carbon-weighted errors of the flux and maximum growth conditions into one value. It does not take the biomass reaction.
* `applyFluxDataConstraints` bounds the exchange fluxes of a model to one condition.

### Biomass

* New: `getGAM` returns the GAM of a model, the size of the ATP coefficient of the biomass pseudoreaction.
* `setGAM` takes `keepOffsetsOf`: the coefficient of the metabolite of that name becomes the value and the other GAM terms shift by the same amount, so a proton coefficient that balances the charge of the other biomass terms keeps its offset. Without it every GAM term is set to the value, as before.

### Fixes

* `getModelFromHomology` reads the rule as a tree, in which `and` binds tighter than `or`, when it removes the placeholder genes of isozymes without an ortholog (was: it removed a placeholder that stood beside an `or` token, also when the placeholder belongs to a complex). A placeholder in an `or` group is removed when the group has a member that is not a placeholder, in nested groups as well. For the rule `(A or B and C) and D` without an ortholog of `B`, where `nA`, `nC` and `nD` are the orthologs of `A`, `C` and `D`, the draft rule is `(nA or (OLD_T_B and nC)) and nD` under `flag`, `(nA or nC) and nD` under `keep` and `nA and nD` under `drop`; it was `nA and nC and nD` under all three. The result differs from before only for rules with unbracketed `and` and `or` or with nested `or` groups.

### Data

* The KEGG assets are the `kegg120` release of `toolbox-assets` (was: `kegg118`), and `fetchToolboxAsset` reads the manifest `manifest-v6`.

## 3.0.0b2 (2026-11-01)

Second beta toward 3.0. Changes below are relative to 3.0.0b1.

### Breaking changes

* The folder layout changed (see Repository layout and downloads); code that adds RAVEN folders to the path or addresses binaries by path needs the new paths.
* `fetchRavenDataAsset` is replaced by `fetchToolboxAsset`.
* `gapFillMILP` returns `[addedRxns, newModel, exitFlag]` and has no `weights` option.
* `sortModel` keeps the directions of the reactions unless `sortReversible` is requested (was: it sorted them by default).
* `parseTaskList` refuses a binary `.xls` file.
* `gapReport`, `scaleBiomassFraction`, `getModelFromHomology` and `getIndexes` raise errors in cases they accepted before (see below).

### Repository layout and downloads

* The MATLAB code is in `src/` (was: folders in the repository root), the tests in `tests/` (was: `testing/`), the generated help pages in `docs/html/` (was: `doc/`), the readme files in `docs/readme/`, the logo in `img/` (was: `RAVEN.png`), and the tutorials in `tutorials/` with data under `tutorials/data` (was: `tutorial/`). The external software is in `src/external` (was: `software/`). `checkRaven`, `downloadRavenBinaries`, `getBlast`, `getDiamond`, `getKEGGModelForOrganism`, `optimizeProb`, `setRavenSolver` and `updateDocumentation` use the new paths.
* `parseHPA`, `parseHPArna` and `scoreModel` are in `INIT/` (was: `omics/`, which is removed). `tOmics.m` is merged into `tINIT.m`.
* `fetchToolboxAsset` replaces `fetchRavenDataAsset`, and assets are downloaded from `CompMetEng/toolbox-assets` (was: raven-data). `downloadRavenBinaries`, `buildGlobalKEGGModel`, `getKEGGModelForOrganism`, `getModelFromKEGG`, `getPhylDist`, `keggDataVersion` and `checkRaven` use it.
* `fetchToolboxAsset` downloads to a `.part` file and checks the SHA-256 sum listed in the `manifest-v3` of toolbox-assets. A mismatch deletes the file and raises an error; an asset that the manifest does not list, or a manifest that cannot be read, gives a warning.
* The repository, documentation and version-check links point to `CompMetEng`.

### I/O

* `writeYAMLmodel` writes an ec reaction without enzymes (a row of zeros in `model.ec.rxnEnzMat`) with no `enzymes` entry (was: `- enzymes: !!omap` with nothing under it, which is not valid YAML). `readYAMLmodel` reads a missing `enzymes` entry as a reaction without enzymes, and reads `- enzymes: !!omap` with no entries and `- enzymes: !!omap []` from files written by earlier versions.
* `readYAMLmodel` reads notes maps (as written by cobrapy and raven-toolbox) into `metNotes` and `rxnNotes` (was: the error "Unknown entry"), reads folded scalars whose continuation starts with `-`, and keeps one `model.subSystems` entry per reaction (was: empty entries were dropped, so later subsystems sat on the wrong reaction).
* `exportForGit` raises `RAVEN:notMainBranch` when a RAVEN checkout is on a branch other than `main` or `master`.
* `writeYAMLmodel` writes the enzymes of each `ec-rxns` entry indented under `- enzymes` (was: at the indentation of the key, which ruamel.yaml could not read), quotes the YAML 1.1 booleans (`y`, `n`, `yes`, `no`, `on`, `off` in any case), and writes non-integers with the shortest digits that read back exactly. `printOrange` prints `\n` as a line break.
* `exportForGit`: the txt table is headed `Rxn id`, writes bounds and objective with the digits needed to read them back and pads no field. The output folder is created with its parents also when `subDirs` is false, and the logical flags are validated.

### Manipulation

* `mergeCompartments`: a merged metabolite is the copy already in compartment `s`, if any,
  otherwise the copy whose id sorts first, with every field of that copy (was: the first copy
  in model order), so `ACCOA_c` and `ACCOA_m` become `ACCOA_c` whatever their order.
* `simplifyModel` with `constrainReversible`: on a model without a reversible reaction this step
  changes nothing (was: an error "logical indices ... outside of the array bounds", as
  `getAllowedBounds` took the empty reaction list for all reactions). `prepINITModel` therefore
  runs on a model whose reactions are all irreversible after the first simplification, with the
  result of raven-toolbox's `prep_init_model`.
* `removeGenes`: the help states that, when at least one of the requested genes is in the model,
  genes no remaining reaction uses are removed as well; when none is, no gene, reaction or bound
  changes.

### Gap-filling

* `gapFillTopological`: without `targets` and without an objective reaction it raises
  `RAVEN:badInput` (was: an error without identifier). Help states the default seeds and
  targets.
* `checkProduction` with `checkNeededForProduction`: the returned `model` holds excretion
  reactions only (was: the excretion reaction of the last metabolite in `notProduced` was
  returned as an uptake reaction). This matters for code that uses the fifth output.

### Curation

* `renameModelGenes` with a file path as `geneTable`: the table is read and the genes are
  renamed (was: an error `MATLAB:invalidConversion` when the message that names the file
  was printed).

### Queries

* `getIndexes` with type `'metnames'` and `returnLogical` true: raises `RAVEN:badInput` (was:
  the error "Unable to use a value of type cell as an index"). A name can match several
  metabolites, so no single logical vector is defined.

### Analysis

* `findGeneDeletions` with `'dgd'`: `grRatioMuts` has one element per gene pair, as the help
  states (was: twice as many, the second half zero). This matters for code that indexes
  `grRatioMuts` by the number of its elements.

### Context-specific models (ftINIT / tINIT)

* `ftINIT` with `resolveTies`: each main-extraction step takes its fluxes from the
  least-total-flux solution for the tie-broken on/off state, so the direction and magnitude
  at which the next step forces a reaction do not depend on the solver's vertex.
  That phase stops at a relative or absolute gap of 1e-6.
* `ftINIT` with `resolveTies`: among the least-total-flux solutions, each main-extraction
  step takes its fluxes from the one with the least id-rank-weighted backward flux, so the
  direction of a flux that carries the same total either way no longer depends on the
  solver. The id-rank phases rank a merged reaction by the smallest original reaction id in
  its group, so they do not depend on which member names it.
* `ftINITInternalAlg` with `resolveTies`: when the primary solve stops at the time limit, the
  tie-break phases are skipped and the primary solution is kept, as in raven-toolbox (was: the
  phases ran on the unproven incumbent). The count and id-rank phases get half of
  `params.TimeLimit` each, rounded down and at least 1 s (was: the full limit).
* `ftINIT` with `resolveTies`: the last step skips the minimal-flux and direction phases, as
  no step reads its fluxes (new `ftINITInternalAlg` argument `pinFluxes`). The reaction set
  does not change; the fluxes and `metProduction` of the last step are those of the id-rank
  phase.
* `ftINITInternalAlg`: new optional positional arguments `rankKeys` (14th, the key each
  reaction is sorted by in the id-rank phases, default `model.rxns`) and `pinFluxes` (15th,
  default `true`). The "tie resolution did not converge" warning of `resolveTies` also names
  `phase2c-minflux` and `phase2d-direction` when the minimal-flux or direction phase does not
  prove optimal.
* `mergeLinear`: groups are numbered 1, 2, ... in the order of the first reaction of each
  group in `origRxnIds` (was: the order in which the reactions were merged).
* `mergeLinear`: a reaction flipped after the first merge pass is the one marked in
  `reversedRxns` (was: the reaction at the same index of the original model).

### Utilities

* `grRuleToDNF`: help states the grammar it reads, that of `parseGrRule` (`and`/`or` in any
  case, `&`, `&&`, `|`, `||`, operators as whole words, so `G1&G2` is one gene id), and that a
  malformed rule raises `RAVEN:badGrRule`.
* `checkRaven`: when the binaries cannot be downloaded, the message names the `RAVEN-<tag>-full.zip` bundle attached to each release for an offline install (was: "the `*-binaries` RAVEN release").

### Homology and curation

* `getModelFromHomology` has the options `complexPolicy` (`flag`, `keep` or `drop`: how a reaction is treated when an `and`-linked subunit has no ortholog), `keepGeneFree` (reactions of the template without a grRule are transferred) and `preserveNotes` (`rxnNotes` and `rxnConfidenceScores` of the template are kept; `rxnReferences` are always kept). A gene that several template genes reach appears once per grRule. The draft has no version, date or description, and the descriptive annotation of the template is not copied (was: those of the templates). A preferred order that removes no gene is accepted (was: an error).
* `getModelFromHomology` raises an error that names the gene ids of the new organism that split in a grRule (whitespace, parentheses, `|` or `&`, for example the UniProt id `sp|P33284|HXK_KLULA`) (was: the ids were accepted).
* New: `hitsFromSuppOrth` reads a `suppOrth.tsv` into a blast structure for `getModelFromHomology`, in both directions, with filters on support, predictors, identity and E-value and the option `proteinToGene` for a protein to gene mapping. `runSuppOrth` runs the `suppOrth` command and reads its output.
* `curateModelFromTables` reads the tables by header name in any order, with optional columns, and writes every supplied field to existing entities (was: `metNotes` and `rxnReferences` were not written). The MIRIAM columns follow the core columns, and grRules go to the right reaction when existing and new reactions are mixed. An empty grRules, lb, ub or rev cell leaves the existing value; the new option `overwriteWithEmpty` (default `true`) decides whether other empty cells clear a field. Cells are read without evaluating text: numeric cells accept plain decimals, `Inf` and `NaN`, and lb, ub and rev accept `true` and `false`; commas, hexadecimal numbers and expressions raise `RAVEN:badInput`. A file, column, gene-rule or repeated-id error raises `RAVEN:badInput`.
* `scaleBiomassFraction` raises an error when the balancing component would get a fraction of 0 or less (was: the balancing pseudoreaction was inverted), when it has no current fraction (was: balancing was skipped) or when it is not a component of the biomass. The new argument `targetTotal` sets the balanced total of the biomass.
* `setGAM` and `scaleBiomassPseudoreaction` raise an error before the model changes: `setGAM` when the NGAM reaction is missing and `scaleBiomassPseudoreaction` when the proton metabolite is missing. `setGAM` refuses `ngamValue` without `ngamRxn`, and an empty `ngamRxn` counts as not given.
* `sortModel` keeps the directions of the reactions unless `sortReversible` is requested (was: the default sorted them). `generateNewIds` takes the numerically largest id and counts only finite integer suffixes.
* `replaceMets`: the final `contractModel` call is restricted to the surviving metabolite (was: unrelated duplicate reactions were merged as well).
* `addIdentifierPrefix` prefixes whole gene ids in grRules (was: an id with a dash, dot or colon, for example `5-HT1A`, got a prefix at every word start, so `exportModel` failed).
* `getIndexes` with an ambiguous `name[comp]` raises an error that names the matching metabolites.
* `gapFillMILP` adds database reactions only and does not reverse draft reactions, which keep their bounds. The second output `reversedRxns` and the option `weights` are removed. `bigM` replaces infinite bounds of universal reactions; a finite bound is used as it is (was: bounds capped at `bigM`).
* `prepINITModel` raises `RAVEN:badInput` when the task structure has no `id` field or a non-text id.
* `getKEGGModelForOrganism` works with the kegg118 reference model, which has no `rxnNotes` (was: an error when adding the provenance note).
* `gapReport` reports the metabolites that are produced or consumed with the boundary closed for every model (was: only for models with an `unconstrained` field). It closes the reactions of `getExchangeRxns` when the model has no `unconstrained` field, and stops with `RAVEN:infeasibleModel` when the model is infeasible under its own bounds or with its boundary closed, for example with a forced ATP maintenance flux.

### Solvers

* `optimizeProb` returns the logical `res.hitTimeLimit` for every solver. `runINIT` and `ftINITInternalAlg` raise "Time limit reached without finding a solution" (was: "The problem is infeasible" with every solver except Gurobi). `getMinNrFluxes` returns exit code -2 for a solution that is not proven optimal at the time limit (was: 1 with Gurobi), and -1 with a warning when no solution came back.
* `optimizeProb` solves MILPs, including those of `gapFillMILP`, `fillGaps`, `getMinimalMedium`, `getMinNrFluxes`, `ftINIT` and `runINIT`, with the bundled GLPK and on the GLPK of the COBRA Toolbox, with a `RAVEN:glpkMILP` warning (was: refused).

### Sampling and reporting

* `reporterMetabolites` uses the population standard deviation for the background, which gives the scores of raven-toolbox (was: the sample standard deviation). The score is 0 when the spread of the background is 0 or at rounding level, P-values outside [0, 1] are refused, and metabolites without a score are dropped from all result fields.
* `sampleChebyshevCenter` passes a sparse constraint matrix, so `randomSampling` with the method `'chrr'` works with Gurobi (was: Gurobi rejected the dense matrix).
* `sampleACHR` corrects the flux vectors towards `S*v = 0` every few steps and before each sample, and keeps them within the bounds. It raises the warning `sampleACHR:steadyStateNotRestored` when a sample keeps a residual above 1e-9 relative (was: the residual of `S*v` grew exponentially, up to 9 after 100 steps).
* `haveFlux` returns all reactions as blocked when the simplification removes every reaction (was: a GLPK error on an empty matrix).

### Tasks

* `parseTaskList` reads `false` and `0` as false, trims `;` lists, ignores the case of headers, keeps empty CHANGED bounds as `NaN`, and reads `no` as false. `fitTasks` leaves a bound unchanged when the CHANGED LB or UB is `NaN`. An absent IN LB, IN UB, OUT LB or OUT UB column gives the default bounds 0 and 1000. Comment rows and orphan rows are skipped with a warning, a non-numeric bound raises `RAVEN:badInput`, and a binary `.xls` file is refused with `RAVEN:badInput` (save it as `.xlsx` or `.txt`).
* `checkTasks` warns when a task metabolite matches several model metabolites. `removeLowScoreGenes` keeps the first gene of the rule on a tie.
* `ftINIT` removes the genes of removed reactions from the output.

### Documentation

* Help blocks of 176 files are rewritten in impersonal, present-tense wording with British spelling; the code is unchanged. Statements that differed from the code are corrected, for example `simplifyModel` `deleteDuplicates` (first occurrence kept), `removeBadRxns` `refModel`, `replaceMets` outputs, `getMinNrFluxes` `params`, `checkRaven` `developMode` and the `downloadRavenBinaries` offline bundle. `reverseRxns` has the RAVEN 3 help structure.

## 3.0.0b1 (2026-09-07)

First beta toward 3.0. Changes below are relative to RAVEN 2.9.3. The last 2.x release is 2.11.4:
a reorganized codebase, fewer toolbox dependencies, hardened I/O and MILP algorithms, plus
capabilities backported from the `raven-toolbox` (Python) port.

### Repository & tooling

* Repo reorganized from a flat layout into functional folders (`analysis/`, `annotation/`,
  `biomass/`, `comparison/`, `conversion/`, `gapfilling/`, `io/`, `manipulation/`, `queries/`,
  `solver/`, `utils/`, etc.).
* Function help blocks reformatted to NumPy-style docstrings; design-rationale, version-history
  and cross-language comments trimmed to current-state prose.
* Allow for positional-or-named function arguments via `parseRAVENargs`. Essential arguments
  are positional, non-compulsory arguments are named.
* Dropped the Statistics, Bioinformatics, Text Analytics and Optimization Toolbox dependencies.
* All 317 `dispEM` call sites across 67 files replaced with native `warning()`/`error()`; new
  `ravenList` for formatted item lists (fixed: was silently dropping its own indent).
* `checkRaven` replaces `checkInstallation`, moved to the repo root, faster checks.
* Universal progress reporting (`progressReport`).
* Poor performing visualization functions removed.

### Reconstruction (KEGG & homology)

* KEGG HMM libraries and external binaries moved out of git to on-demand, SHA256-verified fetch
  from the `raven-data` release repo.
* KEGG artifact set updated 116 → 118.
* Legacy KEGG artifact-builder functions removed, moved to raven-toolbox (Python).
* Recalibration of default HMM cutoffs.
* MetaCyc reconstruction removed, as it persistently yielded high false positive annotations.
* `getModelFromHomology`: recalibration of `minLen` default, token-based GPR rewrite (replaces
  a buggy cleanup regex).
* New `assignCompartments`: functionality-constrained compartment-assignment MILP (WIP).

### Curation

* Genome data utilities for homology-based reconstruction: `getGeneData` (gained a `UniProt`
  output column from the GFF `Dbxref` field; fixed crash when a CDS's `Parent` resolves to no
  gene), `downloadGenomeData`, `processProteinFastaFile`.
* `curateModelFromTables`: fixed missing metabolite-support check.

### I/O

* Legacy pre-L3V1/FBCv2 SBML import removed, only L3V1/FBCv2 remains supported.
* `importExcelModel` removed, to discourage the practice of curating models in Excel.
* New `model.ec` export to Excel (ENZYMES/ENZRXNS sheets).
* Apache POI Excel I/O replaced with a dependency-free OOXML writer.
* Changed YAML file format, to better align with cobrapy and have full compatibility with
  raven-toolbox (Python): fixed quoting; multi-line entries; position-dependent defaults;
  `objective_coefficient` import; empty/missing gene sections; compartment annotations;
  EC-code annotation round-trip.
* Support for `rxnDeltaG`/`metDeltaG` in SBML.

### Manipulation

* `addRxns`: new string keyword for `metsBy`; fixed gene ids shredded by `and`/`or`.
* `addTransport`: fixed row-oriented `metNames`; crash on a compartment with no counterpart
  metabolite; `rxnConfidenceScores`/`rxnDeltaG` defaults.
* `mergeCompartments`: fixed inverted unconstrained warning; stale `compMiriams`.
* `mergeModels`: fixed `metFrom` handling; same-batch id-rename collisions.
* `convertToIrrev`: fixed wrong reverse-copy index.
* `setExchangeBounds`: fixed missing multi-exchange metabolites.
* `closeModel`: fixed `b` growth and `metNotes` padding.
* `replaceMets`: fixed three bugs.
* `deleteUnusedGenes` is now a thin wrapper over `removeReactions`.
* `removeLowScoreGenes`: fixed gene field alignment.
* `permuteModel`: fixed compartment remap.
* `simplifyModel`: fixed dropping task constraints during gap-filling.

### Queries

* `checkModelStruct`: struct-array issues output; fixed two bugs; grRules start/end `and`/`or`
  handling.
* `findPotentialErrors` made public, with parse-tree detection; grRules now parsed into a tree,
  also fixing `removeGenes` and `expandModel`.
* `getExchangeRxns`: fixed index return in both branches, and exchange/transport
  misclassification for boundary-metabolite models.
* `getIndexes`: hash-map lookup, `islogical` fix.
* `getElementalBalance`: empty-reaction fix, new charge-balance check.
* `constructS`/`parseFormulas`: fixed output corruption.
* `findDuplicateRxns` rewritten with `unique(…,'rows')`: O(n log n) instead of O(n²).

### Gap-filling

* New LP/MILP/topological gap-filling algorithms: `gapFillFastCore`, `gapFillSwiftCore`,
 `gapFillMILP` and `gapFillTopological`, in addition to the original `fillGaps` function.
* `makeSomething`/`consumeSomething` merged into `findLeakMetabolite(model, direction, …)`
  (originals kept as thin wrappers).

### Context-specific models (ftINIT / tINIT)

* `getINITModel`/`runINIT` deprecated, in favor of `ftINIT` (a separate, faster
  reimplementation that does not call `runINIT`). Code is still available for now, as
  published Human-GEM-derived models were built with tINIT.
* `ftINIT` gained per-reaction big-M, essential-reaction clamping, tree-based gene removal;
  `runINIT` gained per-reaction big-M.
* ftINIT gained `resolveTies`/`proveAbsGap` for deterministic MILP tie-breaking.
* `ftINIT`: fixed metabolomics `spdiags` crash; MILP handling under the free solver; gap-fill
  failures reported as success; inverted `allowExcretion` sense in `ftINITInternalAlg`.
* `ftINIT` task gap-filling now edits the reference model in place instead of copying it.
* `getMinNrFluxes`: fixed crash on all-non-negative scores.
* `sortReactionOrder`: fixed scoring the wrong columns.
* `checkTasks`: task loop parallelized via `parfor`.

### Analysis & flux sampling

* FSEOF regression-based target selection with knockdown/knockout classification.
* `reporterMetabolites` exact closed-form background correction.
* `getFluxZ`: fixed inverted sign in the zero-variance branch.
* New analysis utilities: `modelSummary`, `walkFluxes`, `traceFluxPath`, `compareFluxes`.
* New `getMinimalMedium`: MILP-based minimal medium finder.
* `randomSampling`: FVA-based `goodRxns` selection, reproducible seed parameter; fixed
  undefined variable; per-reaction LPs parallelized via `parfor`; CHRR and ACHR flux samplers
  added.
* `compareRxnsGenesMetsComps` folded into `compareMultipleModels`.
* New `diffModels`: structured model comparison.

### Biomass

* `fitParameters`: fixed every `xRxn`'s upper bound set from the first.
* `guessComposition`: fixed unknown metabolite's own coefficient.

### Localization

* WoLF PSORT localization loader removed, replaced by DeepLoc2, MULocDeep, COMPARTMENTS,
  UniProt (WIP).

### Solver

* `optimizeProb`: fixed dead no-op block; SCIP translation; gurobi results; MILP guard.
