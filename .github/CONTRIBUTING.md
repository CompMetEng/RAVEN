## Contributor guidelines

Anybody is welcome to contribute to the development of the RAVEN Toolbox, but please abide by the following guidelines.

Each function should start with a commented section describing the function and explaining the parameters. Existing functions can clarify what style should be used.

### Bugfixes, New Features and Functions
* For any development, whether bug fixes, introducing new functions or new/updated features for existing functions: make a separate branch from `develop` and name the branch for instance after the function/feature you are fixing/developing. If you work on a fix, start the branch name with `fix/`, if you work on a feature, start the branch name with `feat/`. Examples: `fix/format_reactions` or `feat/new_algorithms`.
* Make commits to this branch while developing. Aim for backward compatibility, and try to avoid very new MATLAB functions when possible, to accommodate users with older MATLAB versions.
* When you are happy with your new function/feature, make a pull request to the `develop` branch. Also, see [Pull request](#pull-request) below.

### Semantic Commits
Use semantic commit messages to make it easier to show what you are aiming to do:
* `chore`: updating binaries, KEGG database files, etc.
* `doc`: updating documentation (in `doc` folder) or explanatory comments in functions.
* `feat`: new feature added, e.g. new function introduced / new parameters / new algorithm / etc.
* `fix`: bugfix.
* `refactor`: see [code refactoring](https://en.wikipedia.org/wiki/Code_refactoring).
* `style`: minor format changes of functions (spaces, semi-colons, etc., no code change).

Examples:
```
feat: exportModel additional export to YAML
chore: update KEGG model to version 83.0
fix: optimizeProb parsing results from Gurobi
```
A more detailed explanation or comments can be left in the commit description.

### External Software Update
* The binaries (BLAST+, DIAMOND, HMMER, the solver interfaces, libSBML and the polytope solver) are not in this repository. They are built and released in [toolbox-assets](https://github.com/CompMetEng/toolbox-assets), and RAVEN downloads them.
* After a new release of a bundle there, create a branch from `develop`, for example `chore/update-hmmer`, and change the version in `assetSpec` of `src/installation/downloadRavenBinaries.m`.
* Run the tests in `tests/function_tests/tBinaries.m`, which download and start the programs, and create a Pull Request to the `develop` branch.

### Pull Requests
* No changes should be directly committed to the `main` or `develop` branches. Commits are made to side branches, after which pull requests are made for merging with `main` or `develop`.
* The person making the pull request and the one accepting the merge _cannot_ be the same person.
* Typically, wait a few days before merging, to allow for other developers to inspect the pull request.
* A merge into `main` starts a new release (see [Make a New Release](#make-a-new-release)).

### Versioning
RAVEN Toolbox follows [semantic versioning](https://semver.org/). `version.txt` is on `main` and in releases, and never on `develop`, which is ahead of the last release. Without the file, `checkRaven` reports the version as DEVELOPMENT.

Every pull request to `develop` that users notice adds an entry to the section `Unreleased` of `CHANGELOG.md`. That section becomes the text of the next release.

### Categorize Releases
* PRs pushed into `main` should be patch releases by default.
* Developers who push PRs to `develop` may propose target release categories (e.g. minor or patch) that can be commented on and discussed by reviewers and other developers.
* As a result of the above step, minor releases hopefully can be determined.
* To help the process of categorizing releases, some conditions are suggested qualification for minor releases:
    * with database updates (e.g. KEGG)
    * script reusability (i.e. with parameter changes in RAVEN functions)
    * with binary file changes

## Make a New Release
1. Start the workflow [Prepare release](https://github.com/CompMetEng/RAVEN/actions/workflows/prepare-release.yml) with the version, for example `3.0.0` (the tags have no `v`). It releases `develop`, or another branch, tag or commit given as `source`. It creates the branch `release/<version>` with `version.txt`, the version in `CHANGELOG.md` and the regenerated `docs/html/`.
2. Open the pull request to `main` with the link in the run summary, check it, and merge it with *Create a merge commit*.
3. The workflow [Release packages](https://github.com/CompMetEng/RAVEN/actions/workflows/release-bundle.yml) creates a draft release with the full package, and with the Add-On if its identifier is set. Check the files and the text, and publish the draft. GitHub then creates the tag. The workflow [Upload to Zenodo](https://github.com/CompMetEng/RAVEN/actions/workflows/zenodo.yml) then makes a new version of the [RAVEN record](https://doi.org/10.5281/zenodo.3689518) with the full packages of the newest releases of RAVEN and raven-toolbox, except for a pre-release.
4. The workflow [Merge main into develop](https://github.com/CompMetEng/RAVEN/actions/workflows/merge-back.yml) creates a branch from `develop` with the release, without `version.txt`. Open the pull request with the link in the run summary, and merge it with *Create a merge commit*. A squash merge makes the next release conflict with `main`.

A fix of a release without the other changes of `develop` is made on a branch from the tag of the release. Add a section `## Unreleased` with the fix to its `CHANGELOG.md`, and give the branch as `source`.
