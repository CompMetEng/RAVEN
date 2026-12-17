function [binDir, reason] = downloadPolytopeSolver(build, quiet)
% downloadPolytopeSolver  Provide the compiled solver of the PolytopeSampler.
%
% The sampler of sampleCRHMC needs a compiled mex solver (a sparse Cholesky
% factorisation in double and double-double precision). The files are not part
% of the RAVEN repository. This function downloads the bundle for the current
% platform from the toolbox-assets repository
% (https://github.com/CompMetEng/toolbox-assets) into
% src/external/PolytopeSampler/resources/bin/<build> when it is missing, and
% returns that folder. If that folder cannot be written (a read-only
% installation), the files go to a folder of the MATLAB preferences, or to the
% temporary folder if that is not writable either. A folder that holds no solver
% files, or a bundle that cannot be unpacked, is replaced by a new download.
%
% Two builds exist. 'serial' runs the lanes of the solver one after the other
% and is available for Linux, macOS and Windows. 'openmp' runs the lanes that
% need double-double precision in parallel threads and is available for Linux
% (x86_64); it gives the same numbers as 'serial', bit by bit, and is up to
% four times faster per chain on large models. The macOS (Apple silicon) and
% Windows bundles are the prebuilt files of the PolytopeSampler package. There
% is no bundle for Intel macOS and Linux on ARM.
%
% Parameters
% ----------
% build : char
%     'serial' or 'openmp'.
% quiet : logical
%     do not warn if the bundle cannot be downloaded (default false). A bundle
%     that cannot be downloaded is not tried again in the same MATLAB session.
%
% Returns
% -------
% binDir : char
%     the folder with the mex files, or '' if there is no bundle of this build
%     for the platform or it cannot be downloaded or unpacked (then no error is
%     raised, so that the caller can choose another build).
% reason : char
%     why binDir is empty ('' if it is not).
%
% Notes
% -----
% The environment variable RAVEN_POLYTOPE_SOLVER_DIR points to a local folder
% that replaces the download. The folder holds the bundles under their asset
% names (for example polytopesampler-f85505c-1-linux-x86_64.zip), or the
% unpacked files in a subfolder named after the build ('serial', 'openmp').
% The bundles are unpacked into a temporary folder in that case, with a name
% that is unique to the process. A variable that is set but empty counts as not
% set. A folder or bundle without solver files, or a bundle that cannot be
% unpacked, gives a warning and the empty result (nothing is downloaded then).
%
% Examples
% --------
%     binDir = downloadPolytopeSolver('openmp');
%
% See also
% --------
% sampleCRHMC, fetchToolboxAsset, downloadRavenBinaries

if nargin < 2
    quiet = false;
end
persistent failed unpacked ready
if isempty(ready)
    failed = struct('build', {}, 'reason', {});
    unpacked = containers.Map();
    ready = true;
end
tag = 'polytopesampler-f85505c-1';
version = 'f85505c-1';
binDir = '';
reason = '';
if ~ismember(build, {'serial', 'openmp'})
    error('RAVEN:badInput', 'downloadPolytopeSolver: the build must be ''serial'' or ''openmp''.');
end
[plat, platDescription] = solverPlatform();
if isempty(plat)
    reason = sprintf('there is no compiled solver for this platform (%s)', platDescription);
    failed = giveUp(failed, build, reason, quiet, true);
    return
end
if strcmp(build, 'openmp') && ~strcmp(plat, 'linux-x86_64')
    reason = 'the OpenMP build exists only for Linux on x86_64';
    return
end
if strcmp(build, 'serial')
    asset = ['polytopesampler-' version '-' plat '.zip'];
else
    asset = ['polytopesampler-openmp-' version '-' plat '.zip'];
end

% a local folder replaces the download
localDir = strtrim(getenv('RAVEN_POLYTOPE_SOLVER_DIR'));
if ~isempty(localDir)
    if ~isfolder(localDir)
        reason = sprintf('RAVEN_POLYTOPE_SOLVER_DIR (%s) is not a folder', localDir);
    elseif isfolder(fullfile(localDir, build))
        if hasSolverFiles(fullfile(localDir, build), '')
            binDir = fullfile(localDir, build);
            return
        end
        reason = sprintf('the folder %s has no solver files', fullfile(localDir, build));
    elseif ~isfile(fullfile(localDir, asset))
        reason = sprintf('RAVEN_POLYTOPE_SOLVER_DIR (%s) has no folder ''%s'' and no file %s', localDir, build, asset);
    else
        zipFile = fullfile(localDir, asset);
        d = dir(zipFile);
        key = sprintf('%s|%d|%.5f', zipFile, d.bytes, d.datenum);
        if isKey(unpacked, key) && hasSolverFiles(unpacked(key), '')
            binDir = unpacked(key);
            return
        end
        % a new folder for every process, so that sessions do not unpack into each other's files
        target = tempname;
        try
            unzip(zipFile, target);
            if ~hasSolverFiles(target, '')
                error('the file holds no solver files');
            end
            unpacked(key) = target;
            binDir = target;
            return
        catch ME
            if isfolder(target)
                rmdir(target, 's');
            end
            reason = sprintf('cannot unpack %s: %s', zipFile, strrep(ME.message, newline, ' '));
        end
    end
    failed = giveUp(failed, build, reason, quiet, false);
    return
end

repoBin = fullfile(findRAVENroot(), 'src', 'external', 'PolytopeSampler', 'resources', 'bin');
roots = [{repoBin}, cacheRoots()];
for k = 1:numel(roots)
    if hasSolverFiles(fullfile(roots{k}, build), version)
        binDir = fullfile(roots{k}, build);
        return
    end
end
known = find(strcmp({failed.build}, build), 1);
if ~isempty(known)
    reason = failed(known).reason;
    return
end
installRoot = '';
for k = 1:numel(roots)
    if isWritable(roots{k})
        installRoot = roots{k};
        break
    end
end
if isempty(installRoot)
    reason = 'no folder is writable for the solver files (the RAVEN folder, the MATLAB preferences folder and the temporary folder)';
    failed = giveUp(failed, build, reason, quiet, true);
    return
end
if k > 1 && ~quiet
    fprintf('The RAVEN folder is not writable; the PolytopeSampler solver goes to %s.\n', installRoot);
end
try
    binDir = fullfile(installRoot, build);
    install(installRoot, binDir, tag, asset, version);
catch ME
    binDir = '';
    reason = strrep(ME.message, newline, ' ');
    failed = giveUp(failed, build, reason, quiet, true);
end
end

function failed = giveUp(failed, build, reason, quiet, remember)
% report that there is no solver; a failure of the download is remembered
if remember
    failed(end+1) = struct('build', build, 'reason', reason);
end
if ~quiet
    warning('RAVEN:sampling', 'Cannot get the %s solver of the PolytopeSampler: %s', build, reason);
end
end

function install(root, binDir, tag, asset, version)
% Download the bundle into root and unpack it to binDir. A file that cannot be
% unpacked (a corrupt or truncated download) is deleted and fetched once more.
[~, suffix] = fileparts(tempname);
part = [binDir '.part_' suffix];
for attempt = 1:2
    zipFile = fetchToolboxAsset(root, tag, asset);
    try
        if isfolder(part)
            rmdir(part, 's');
        end
        unzip(zipFile, part);
        if ~hasSolverFiles(part, version)
            error('the bundle holds no solver files of version %s', version);
        end
        break
    catch ME
        if isfolder(part)
            rmdir(part, 's');
        end
        delete(zipFile);
        if attempt == 2
            error('the downloaded file %s cannot be used (%s); it was deleted', asset, strrep(ME.message, newline, ' '));
        end
    end
end
if isfolder(binDir)
    rmdir(binDir, 's');
end
movefile(part, binDir);
delete(zipFile);
end

function ok = hasSolverFiles(folder, version)
% true if the folder has the compiled solver (and, if version is given, the
% VERSION file with that content)
ok = false;
if ~isfolder(folder) || isempty(dir(fullfile(folder, ['PackedChol0*.' mexext])))
    return
end
if ~isempty(version)
    versionFile = fullfile(folder, 'VERSION');
    ok = isfile(versionFile) && strcmp(strtrim(fileread(versionFile)), version);
else
    ok = true;
end
end

function roots = cacheRoots()
% folders for the solver files if the RAVEN folder cannot be written
roots = {};
try
    roots{end+1} = fullfile(prefdir, 'RAVEN', 'polytopesolver');
catch
end
user = getenv('USER');
if isempty(user)
    user = getenv('USERNAME');
end
roots{end+1} = fullfile(tempdir, ['RAVEN_polytopesolver_' regexprep(user, '[^\w]', '_')]);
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

function [plat, description] = solverPlatform()
% the platform of the bundles ('' if there is none) and a description for messages
arch = computer('arch');
description = arch;
switch arch
    case 'win64'
        plat = 'windows-x86_64';
    case 'maca64'
        plat = 'macos-arm64';
    case 'maci64'
        plat = '';
        description = 'macOS on Intel processors';
    case 'glnxa64'
        plat = 'linux-x86_64';
        [status, machine] = system('uname -m');
        if status == 0 && ~isempty(regexp(strtrim(machine), '^(aarch64|arm)', 'once'))
            plat = '';
            description = ['Linux on ' strtrim(machine)];
        end
    otherwise
        plat = '';
end
end
