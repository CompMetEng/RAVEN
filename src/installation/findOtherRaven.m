function others = findOtherRaven(ravenDir)
% findOtherRaven  Find other RAVEN installations on the MATLAB path.
%
% A folder on the path belongs to another installation when it, or a folder
% above it, is the root of RAVEN 2 (it holds installation/checkInstallation.m)
% or of RAVEN 3 (it holds checkRaven.m or checkInstallation.m), and is not
% ravenDir. A checkInstallation.m that does not mention RAVEN is ignored. An
% installation is also found when only some of its folders are on the path.
%
% Parameters
% ----------
% ravenDir : char
%     root of the RAVEN installation that is not reported (default the one
%     that this function belongs to).
%
% Returns
% -------
% others : struct
%     one element per installation, with the fields folder (its root) and
%     version (the content of version.txt, or 'development version' without
%     that file). Empty when there is no other installation.
%
% Examples
% --------
%     others = findOtherRaven();
%
% See also
% --------
% removeRavenFromPath, checkFunctionUniqueness, checkRaven

if nargin < 1 || isempty(ravenDir)
    %This file is in src/installation. findRAVENroot is not used, because it can
    %be the one of another RAVEN version on the path.
    ravenDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end

%The folders on the path outside ravenDir and the folders above them, each one once
level = unique(strsplit(path(),pathsep));
level = level(~strcmp(level,ravenDir) & ~startsWith(level,[ravenDir filesep]));
folders = {};
while ~isempty(level)
    level = setdiff(level,[folders,{''}]);
    folders = [folders,level]; %#ok<AGROW>
    level = unique(cellfun(@fileparts,level,'UniformOutput',false));
end

others = struct('folder',{},'version',{});
for i = 1:numel(folders)
    folder = folders{i};
    isRoot = isfile(fullfile(folder,'checkRaven.m')) || ...
        isRavenCheck(fullfile(folder,'installation','checkInstallation.m')) || ...
        isRavenCheck(fullfile(folder,'checkInstallation.m'));
    %The installation folder of RAVEN 2 holds checkInstallation.m too
    [parent,name] = fileparts(folder);
    isSubfolder = strcmp(name,'installation') && isfile(fullfile(parent,'installation','checkInstallation.m'));
    if ~isRoot || isSubfolder
        continue
    end
    currVer = 'development version';
    versionFile = fullfile(folder,'version.txt');
    if isfile(versionFile)
        currVer = strtrim(fileread(versionFile));
    end
    others(end+1) = struct('folder',folder,'version',currVer); %#ok<AGROW>
end
end

function yes = isRavenCheck(file)
% True for a checkInstallation.m of RAVEN; other toolboxes can use the same name
yes = isfile(file) && contains(fileread(file),'RAVEN');
end
