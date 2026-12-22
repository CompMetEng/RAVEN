function removeRavenFromPath(folder)
% removeRavenFromPath
%   This function removes all RAVEN directories and subdirectories from the
%   MATLAB path and saves the path. The RAVEN folder itself is kept. If RAVEN
%   is installed as MATLAB Add-On, the function raises an error that
%   advises uninstalling RAVEN via the Add-On Manager.
%
% Parameters
% ----------
%   folder      char, root of one RAVEN installation, for example of an
%               older version that findOtherRaven reports. Only this folder
%               and its subdirectories are removed from the path, and other
%               RAVEN installations stay. (optional, default all RAVEN
%               installations)
%
% Usage: removeRavenFromPath(folder)

if nargin > 0 && ~isempty(folder)
    folder = regexprep(char(folder),'[\\/]+$','');
    currPath = strsplit(path(),pathsep);
    toRemove = currPath(strcmp(currPath,folder) | startsWith(currPath,[folder filesep]));
    if isempty(toRemove)
        error('RAVEN:badInput','%s is not on the MATLAB path.',folder);
    end
    rmpath(toRemove{:});
    savepath;
    return
end

% Check for installation as Add-On
addList = matlab.addons.installedAddons;
if any(strcmp(addList.Name,'RAVEN Toolbox'))
    error(['RAVEN is installed as MATLAB Add-On. You should uninstall RAVEN via '...
        'the Add-On Manager instead. Once uninstalled, you may attempt to run '...
        'removeRavenFromPath again to remove any potential remaining RAVEN installations.'])
end

% Folders on the path that belong to a RAVEN installation, found by the
% folder of ravenCobraWrapper
currPath  = transpose(strsplit(path(),pathsep));
isRaven   = cellfun(@(x) isfile(fullfile(x,'ravenCobraWrapper.m')),currPath);
ravenPath = unique(regexprep(currPath(isRaven),'([\\/]src)?[\\/](struct_)?conversion$',''));
addOnDir = contains(ravenPath,'MATLAB Add-Ons');
if any(addOnDir)
    warning(['RAVEN is installed as MATLAB Add-On at the following directory, but MATLAB '...
        'somehow does not recognize this installation. You are advised to manually delete '...
        'the directory to remove any RAVEN remnants: ' ravenPath{addOnDir}]);
end
ravenSubDirs = {};
if ~isempty(ravenPath)
    ravenSubDirs = currPath(ismember(currPath,ravenPath) | startsWith(currPath,strcat(ravenPath,filesep)));
end
% Remove from path
if ~isempty(ravenSubDirs)
    rmpath(ravenSubDirs{:});
    savepath;
end
end
