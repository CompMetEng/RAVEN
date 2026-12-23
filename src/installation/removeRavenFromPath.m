function removeRavenFromPath(folder)
% removeRavenFromPath
%   This function removes RAVEN directories and subdirectories from the
%   MATLAB path, saves the path and prints which installations it removed. No
%   files are deleted.
%
%   Without input, every RAVEN installation on the path is removed, including
%   the one that this function belongs to. If that one is a MATLAB Add-On,
%   the function raises an error, because MATLAB adds an Add-On to the path
%   again until it is uninstalled.
%
% Parameters
% ----------
%   folder      char, root of one RAVEN installation, for example of an
%               older version that findOtherRaven reports. Only this folder
%               and its subdirectories are removed from the path, and other
%               RAVEN installations stay, also one inside this folder that
%               this function belongs to. (optional, default all RAVEN
%               installations)
%
% Usage: removeRavenFromPath(folder)

% This file is in src/installation. findRAVENroot is not used, because it can
% be the one of another RAVEN version on the path.
ownRoot  = fileparts(fileparts(fileparts(mfilename('fullpath'))));
currPath = strsplit(path(),pathsep);
isOwn    = isInFolder(currPath,ownRoot);

if nargin > 0 && ~isempty(folder)
    folder = regexprep(char(folder),'[\\/]+$','');
    toRemove = isInFolder(currPath,folder);
    if startsWith(ownRoot,[folder filesep])
        toRemove = toRemove & ~isOwn;
    end
    if ~any(toRemove)
        error('RAVEN:badInput','%s is not on the MATLAB path.',folder);
    end
    roots = {folder};
else
    others = findOtherRaven(ownRoot);
    installType = 2;
    if strcmp(which('checkRaven'),fullfile(ownRoot,'checkRaven.m'))
        [~,installType] = checkRaven('versionOnly');
    end
    if installType == 1
        found = '';
        if ~isempty(others)
            found = [' To remove only another version from the path, run removeRavenFromPath(folder) '...
                'with its folder: ' strjoin({others.folder},', ')];
        end
        error('RAVEN:addOn',['This RAVEN version is installed as MATLAB Add-On. Uninstall it under '...
            'Add-Ons > Manage Add-Ons (from R2025a: the Add-Ons panel).%s'],found)
    end
    roots = {others.folder};
    toRemove = false(size(currPath));
    for i = 1:numel(roots)
        toRemove = toRemove | isInFolder(currPath,roots{i});
    end
    toRemove = toRemove | isOwn;
    if any(isOwn)
        roots = [{ownRoot},roots];
    end
    if ~any(toRemove)
        fprintf('No RAVEN installation is on the MATLAB path.\n')
        return
    end
end

rmpath(currPath{toRemove});
for i = 1:numel(roots)
    label = '';
    if strcmp(roots{i},ownRoot)
        label = ' (the version that ran this function)';
    end
    fprintf('Removed from the MATLAB path: %s%s\n',roots{i},label)
end
addOns = roots(contains(roots,'MATLAB Add-Ons'));
if ~isempty(addOns)
    warning('RAVEN:addOnFolder',['MATLAB adds an Add-On to the path again at the next start, until it is '...
        'uninstalled under Add-Ons > Manage Add-Ons (from R2025a: the Add-Ons panel). If it is not '...
        'listed there, delete its folder: %s'],strjoin(addOns,', '))
end
if savepath ~= 0
    warning('RAVEN:pathNotSaved',['MATLAB cannot save the path to %s. The removed folders can be '...
        'on the path again after a restart of MATLAB.'],which('pathdef.m'))
end

% RAVEN 2 reads its location from this preference
if any(strcmp(roots,ownRoot)) && ispref('RAVEN','ravenPath') && strcmp(getpref('RAVEN','ravenPath'),ownRoot)
    rmpref('RAVEN','ravenPath');
end
end

function yes = isInFolder(paths,folder)
yes = strcmp(paths,folder) | startsWith(paths,[folder filesep]);
end
