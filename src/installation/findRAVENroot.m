function [ravenPath, prevDir] = findRAVENroot()
% findRAVENroot
%   Finds the root of the RAVEN directory by searching for the path to
%   checkRaven.m. Can also record the current directory, for functions that use
%   the ravenPath to navigate to a precise folder and return to the previous
%   directory afterwards. See, for example, optimizeProb calling glpk.
%
%   The search starts at the location of this function file and moves up the
%   directory tree. The RAVEN.ravenPath preference is used only if no
%   checkRaven.m is found there, because RAVEN 2 stores its own location in the
%   same preference.
%
%   The resolved path is cached for the rest of the MATLAB session, because
%   the function is called on every solver invocation. `clear findRAVENroot`
%   drops the cached path.

persistent cachedPath
prevDir = pwd();
if ~isempty(cachedPath)
    ravenPath = cachedPath;
    return;
end

ravenPath = fileparts(mfilename('fullpath'));
while ~isfile(fullfile(ravenPath,'checkRaven.m'))
    parent = fileparts(ravenPath);
    if strcmp(parent,ravenPath)
        ravenPath = '';
        break
    end
    ravenPath = parent;
end
if isempty(ravenPath) && ispref('RAVEN','ravenPath')
    prefPath = getpref('RAVEN','ravenPath');
    if isfile(fullfile(prefPath,'checkRaven.m'))
        ravenPath = prefPath;
    end
end
if isempty(ravenPath)
    error('Cannot find the RAVEN root directory. Make sure you have not removed the checkRaven.m file from your RAVEN installation.')
end
cachedPath = ravenPath;
end
