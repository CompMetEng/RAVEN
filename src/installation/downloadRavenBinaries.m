function result = downloadRavenBinaries(items, varargin)
% downloadRavenBinaries  Download the compiled files that RAVEN uses.
%
% Downloads binaries from the toolbox-assets repository
% (https://github.com/CompMetEng/toolbox-assets) for the platform of the
% current MATLAB. Files that are present are not downloaded again, and the
% checksum of a download is verified as described in fetchToolboxAsset. The
% function does not raise an error when an item cannot be provided (offline,
% no bundle for the platform, folder not writable); it reports the reason in
% the output and with the warning RAVEN:downloadRavenBinaries:item.
%
% RAVEN functions that need an item, such as importModel, call this function
% with errorOnFailure, so a missing item is downloaded on first use. An item
% is unpacked in a temporary folder and then moved to its place, so several
% MATLAB processes can request it at the same time.
%
% Where the files go: into src/external of RAVEN, each item in its own
% folder. If that folder cannot be written (for example a read-only
% installation), the files go to a folder of the MATLAB preferences that
% belongs to this RAVEN version, or to the temporary folder if that is not
% writable either, and the folder is added to the MATLAB path. The MATLAB
% preference RAVEN/binaryDir, if set, names a folder that replaces
% src/external.
%
% Parameters
% ----------
% items : char or cell array of char
%     'default' (also when omitted or empty): the files that RAVEN needs to
%     run, 'highs', 'libsbml' and 'polytope'. 'full': every item below for which
%     a build exists for this platform. Or one
%     or more of
%
%     - 'highs', 'glpk', 'scip' : MEX interfaces of the solvers (folders
%       highs, GLPKmex and scip). HiGHS is the default solver of RAVEN.
%     - 'libsbml' : the MEX interface of libSBML for model import and export,
%       the package raven_sbml (folder libSBML).
%     - 'polytope' : the compiled solver of the polytope sampler, serial
%       build (see downloadPolytopeSolver).
%     - 'polytope-openmp' : the OpenMP build of the polytope solver, which
%       runs faster on large models (Linux x86_64 only).
%     - 'kegg' : the KEGG data for getKEGGModelForOrganism and
%       buildGlobalKEGGModel (about 350 MB): the core tables and the two HMM
%       libraries, in src/reconstruction/kegg. Use dataDir =
%       fullfile(findRAVENroot(),'src','reconstruction','kegg','kegg120_eukaryotes')
%       (or _prokaryotes; the version is in KEGG_VERSION.md) for the HMM library.
%     - 'blast+', 'diamond', 'hmmer' : the command-line tools for homology
%       searches (folders blast+, diamond and hmmer). The BLAST+ build for
%       macOS on Intel requires macOS 14 or later.
%
% Name-Value Arguments
% --------------------
% errorOnFailure : logical
%     raise an error if an item cannot be provided (default false)
%
% Returns
% -------
% result : struct array
%     one element per item, with the fields item (char), ok (logical, true if
%     the item is present after the call), folder (char, where its files are),
%     and message (char, why an item is not ok).
%
% Examples
% --------
%     downloadRavenBinaries                    % highs, libsbml and polytope
%     downloadRavenBinaries('full')            % everything for this platform
%     downloadRavenBinaries({'blast+','diamond'})
%
% See also fetchToolboxAsset, downloadPolytopeSolver, setRavenSolver, checkRaven.

if nargin < 1 || isempty(items)
    items = 'default';
end
errorOnFailure = false;
if ~isempty(varargin)
    if numel(varargin) == 2 && strcmpi(varargin{1}, 'errorOnFailure')
        errorOnFailure = logical(varargin{2});
    else
        error('RAVEN:downloadRavenBinaries:input', 'The only name-value argument is ''errorOnFailure''.');
    end
end
items = cellstr(items);
if numel(items) == 1 && strcmp(items{1}, 'default')
    items = {'highs','libsbml','polytope'};
elseif numel(items) == 1 && strcmp(items{1}, 'full')
    items = allItems();
    % items without a build for this platform are left out
    plat0 = platformKey();
    keep = true(size(items));
    for k = 1:numel(items)
        if ~isPlatformItem(items{k}, plat0)
            keep(k) = false;
        end
    end
    items = items(keep);
end
items(strcmp(items, 'blast')) = {'blast+'};
unknown = setdiff(items, allItems());
if ~isempty(unknown)
    error('RAVEN:downloadRavenBinaries:unknown', 'Unknown item ''%s''. Use ''default'', ''full'' or any of: %s.', ...
        unknown{1}, strjoin(allItems(), ', '));
end

plat = platformKey();
roots = destinationRoots();
result = struct('item', {}, 'ok', {}, 'folder', {}, 'message', {});
for i = 1:numel(items)
    r = struct('item', items{i}, 'ok', false, 'folder', '', 'message', '');
    try
        if strcmp(items{i}, 'polytope')
            r = providePolytope(r, plat, 'serial');
        elseif strcmp(items{i}, 'polytope-openmp')
            r = providePolytope(r, plat, 'openmp');
        elseif strcmp(items{i}, 'kegg')
            r = provideKegg(r);
        else
            r = provide(r, assetSpec(items{i}, plat), plat, roots);
        end
    catch ME
        r.ok = false;
        r.message = strrep(ME.message, newline, ' ');
    end
    if ~r.ok && ~errorOnFailure
        warning('RAVEN:downloadRavenBinaries:item', 'RAVEN could not provide %s: %s', items{i}, r.message);
    end
    result(end+1) = r; %#ok<AGROW>
end
if errorOnFailure && any(~[result.ok])
    bad = result(~[result.ok]);
    error('RAVEN:downloadRavenBinaries:failed', ['Could not provide %s: %s. Try again with downloadRavenBinaries(''%s''), or install ' ...
        'RAVEN from the full package (RAVEN-<version>-full.zip) of the release, which holds all binaries.'], ...
        bad(1).item, bad(1).message, bad(1).item);
end
end

function list = allItems()
list = {'highs','libsbml','polytope','glpk','scip','blast+','diamond','hmmer','polytope-openmp','kegg'};
end

function tf = isPlatformItem(item, plat)
% True if there is a build of the item for the platform.
switch item
    case {'polytope-openmp'}
        tf = strcmp(plat, 'linux-x86_64');
    case {'kegg'}
        tf = true;
    case 'polytope'
        tf = ~isempty(plat);
    otherwise
        tf = ismember(plat, assetSpec(item, plat).platforms);
end
end

function r = provideKegg(r)
% The KEGG core tables and the HMM libraries go to src/reconstruction/kegg,
% where buildGlobalKEGGModel and getKEGGModelForOrganism look for them.
kver = keggDataVersion();
keggDir = fullfile(findRAVENroot(), 'src', 'reconstruction', 'kegg');
if ~isWritable(keggDir)
    r.message = 'the RAVEN folder src/reconstruction/kegg is not writable';
    return
end
% an extracted copy counts as present
if ~isfolder(fullfile(keggDir, [kver '_core']))
    fetchToolboxAsset(keggDir, kver, [kver '_core.tar.gz']);
end
for name = {[kver '_eukaryotes'], [kver '_prokaryotes']}
    if ~isfile(fullfile(keggDir, [name{1} '.hmm'])) && ~isfile(fullfile(keggDir, [name{1} '.hmm.gz']))
        fetchToolboxAsset(keggDir, kver, [name{1} '.hmm.gz']);
    end
end
r.ok = true;
r.folder = keggDir;
end

function r = provide(r, spec, plat, roots)
% Make one item present: use it where it is, or download it into the first
% writable root.
for k = 1:numel(roots)
    if isfile(fullfile(roots{k}, spec.sub, spec.sentinel))
        r.ok = true;
        r.folder = fullfile(roots{k}, spec.sub);
        onPath(r.folder);
        return
    end
end
if ~ismember(plat, spec.platforms)
    r.message = sprintf('there is no %s build for this platform (%s)', r.item, describePlatform());
    return
end
root = '';
for k = 1:numel(roots)
    if isWritable(roots{k})
        root = roots{k};
        break
    end
end
if isempty(root)
    r.message = 'no folder is writable (the RAVEN folder, the MATLAB preferences folder and the temporary folder)';
    return
end
if k > 1
    fprintf('The RAVEN folder is not writable; %s goes to %s.\n', r.item, root);
end
dest = fullfile(root, spec.sub);
stage = tempname(root);
mkdir(stage);
cleanStage = onCleanup(@() rmdir(stage, 's')); %#ok<NASGU>
zipPath = fullfile(root, spec.asset);
if ~isfile(zipPath) % a ZIP that is already in the folder is used and deleted
    zipPath = fetchToolboxAsset(stage, spec.tag, spec.asset);
end
cleanZip = onCleanup(@() deleteIfFile(zipPath)); %#ok<NASGU>
unpacked = fullfile(stage, 'files');
unzip(zipPath, unpacked);
postProcess(unpacked, spec);
if ~isfile(fullfile(unpacked, spec.sentinel))
    error('the bundle %s does not contain %s', spec.asset, spec.sentinel);
end
moveFiles(unpacked, dest, spec.sentinel);
r.ok = true;
r.folder = dest;
onPath(dest);
rehash
end

function moveFiles(source, dest, sentinel)
% Move all files to dest, with the sentinel as the last one: another MATLAB
% process that finds the sentinel also finds the other files.
files = dir(fullfile(source, '**'));
files = files(~[files.isdir]);
files = fullfile({files.folder}, {files.name});
isSentinel = strcmp(files, fullfile(source, sentinel));
files = [files(~isSentinel) files(isSentinel)];
for k = 1:numel(files)
    target = fullfile(dest, extractAfter(files{k}, strlength(source) + 1));
    if ~isfolder(fileparts(target))
        mkdir(fileparts(target));
    end
    movefile(files{k}, target, 'f');
end
end

function postProcess(dest, spec)
% The macOS command-line tools ship with bare names, but RAVEN calls them with
% the suffix .mac; MATLAB's unzip does not keep the Unix execute permission;
% downloaded files are quarantined by macOS.
if ismac && ~isempty(spec.execs)
    for k = 1:numel(spec.execs)
        bare = fullfile(dest, spec.execs{k});
        if isfile(bare)
            movefile(bare, [bare '.mac']);
        end
    end
end
if isunix
    sfx = '';
    if ismac
        sfx = '.mac';
    end
    for k = 1:numel(spec.execs)
        system(['chmod +x "' fullfile(dest, [spec.execs{k} sfx]) '"']);
    end
    mexFiles = dir(fullfile(dest, '**', ['*.' mexext]));
    for k = 1:numel(mexFiles)
        system(['chmod +x "' fullfile(mexFiles(k).folder, mexFiles(k).name) '"']);
    end
    if ismac
        system(['xattr -dr com.apple.quarantine "' dest '"']);
    end
end
end

function r = providePolytope(r, plat, build)
% The polytope solver has its own download function (sampleCRHMC and
% randomSampling use it); the serial build is the default item.
if isempty(plat)
    r.message = sprintf('there is no polytope solver for this platform (%s)', describePlatform());
    return
end
[binDir, reason] = downloadPolytopeSolver(build, true);
if isempty(binDir)
    r.message = reason;
    return
end
r.ok = true;
r.folder = binDir;
end

function spec = assetSpec(item, plat)
% Release tag, asset name, target folder and the file that shows that the item
% is present. The versions of the bundles are set here and nowhere else.
all4 = {'linux-x86_64','macos-arm64','macos-x86_64','windows-x86_64'};
switch item
    case 'highs'
        spec = mexSpec('highsmex', '1.15.1', 'highs', ['highsmex.' mexext], plat, all4);
    case 'glpk'
        spec = mexSpec('glpkmex', '5.0', 'GLPKmex', ['glpkcc.' mexext], plat, all4);
    case 'scip'
        spec = mexSpec('scipmex', '9.2.4', 'scip', ['scip.' mexext], plat, all4);
    case 'libsbml'
        spec = mexSpec('libsbmlmex', '5.22.0', 'libSBML', fullfile('+raven_sbml', ['TranslateSBML.' mexext]), plat, all4);
    case 'blast+'
        spec = cliSpec('blast', '2.17.0', 'blast+', 'blastp', {'blastp','makeblastdb'}, plat, all4);
    case 'diamond'
        spec = cliSpec('diamond', '2.1.17', 'diamond', 'diamond', {'diamond'}, plat, all4);
    case 'hmmer'
        version = '3.4.0';
        if strcmp(plat, 'windows-x86_64')
            version = '3.3.2';   % native Windows build (Cygwin); reads HMMER3/f
        end
        spec = cliSpec('hmmer', version, 'hmmer', 'hmmsearch', {'hmmsearch'}, plat, all4);
end
end

function spec = mexSpec(bundle, version, sub, sentinel, plat, platforms)
spec = struct('tag', [bundle '-' version], 'asset', [bundle '-' version '-' plat '.zip'], ...
    'sub', sub, 'sentinel', sentinel, 'execs', {{}}, 'platforms', {platforms});
end

function spec = cliSpec(bundle, version, sub, sentinelName, execs, plat, platforms)
% macOS uses a .mac suffix and Windows a .exe suffix (Linux: bare name).
sentinel = sentinelName;
if ispc
    sentinel = [sentinel '.exe'];
elseif ismac
    sentinel = [sentinel '.mac'];
end
spec = struct('tag', [bundle '-' version], 'asset', [bundle '-' version '-' plat '.zip'], ...
    'sub', sub, 'sentinel', sentinel, 'execs', {execs}, 'platforms', {platforms});
end

function plat = platformKey()
% The platform label of the toolbox-assets files ('' if there is none).
switch computer('arch')
    case 'glnxa64'
        plat = 'linux-x86_64';
        [status, machine] = system('uname -m');
        if status == 0 && ~isempty(regexp(strtrim(machine), '^(aarch64|arm)', 'once'))
            plat = '';
        end
    case 'maca64'
        plat = 'macos-arm64';
    case 'maci64'
        plat = 'macos-x86_64';
    case 'win64'
        plat = 'windows-x86_64';
    otherwise
        plat = '';
end
end

function d = describePlatform()
d = computer('arch');
if strcmp(d, 'glnxa64')
    [status, machine] = system('uname -m');
    if status == 0
        d = ['Linux on ' strtrim(machine)];
    end
end
end

function roots = destinationRoots()
% Folders for the downloaded files, in the order of preference.
roots = {};
override = '';
try
    override = getpref('RAVEN', 'binaryDir');
catch
end
if ~isempty(override)
    roots{end+1} = override;
else
    roots{end+1} = fullfile(findRAVENroot(), 'src', 'external');
end
version = 'unknown';
versionFile = fullfile(findRAVENroot(), 'version.txt');
if isfile(versionFile)
    version = strtrim(fileread(versionFile));
end
try
    roots{end+1} = fullfile(prefdir, 'RAVEN', 'external', version);
catch
end
user = getenv('USER');
if isempty(user)
    user = getenv('USERNAME');
end
roots{end+1} = fullfile(tempdir, ['RAVEN_external_' regexprep(user, '[^\w]', '_') '_' regexprep(version, '[^\w]', '_')]);
end

function ok = isWritable(folder)
% true if a file can be created in the folder (which is created if needed)
ok = false;
if ~isfolder(folder) && ~mkdir(folder)
    return
end
[~, name] = fileparts(tempname);
probe = fullfile(folder, ['.write_' name]);
fid = fopen(probe, 'w');
if fid < 0
    return
end
fclose(fid);
delete(probe);
ok = true;
end

function onPath(folder)
% Make the MEX files of a folder that is not under the RAVEN folder findable.
if ~contains([pathsep path pathsep], [pathsep folder pathsep])
    addpath(folder);
end
end

function deleteIfFile(f)
if isfile(f)
    delete(f);
end
end
