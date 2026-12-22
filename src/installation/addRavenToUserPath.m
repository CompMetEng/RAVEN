function addRavenToUserPath(varargin)
% This function writes a startup.m file in the userpath, adding RAVEN (and
% all subdirectories except those with .git or doc in their path) to the
% path each time MATLAB is started.
% The function applies when the user has no rights to save paths to the
% pathdef.m file in the matlabroot, for instance due to a lack of admin
% rights. The startup.m file in the userpath runs at each MATLAB start and
% loads the paths.
%
% Name-Value Arguments
% --------------------
%   overwrite       logical, true if startup.m in the userpath is
%                   overwritten and false if the RAVEN paths are appended
%                   (default true)

p=parseRAVENargs(varargin, {'overwrite',true});
overwrite=p.overwrite;

% Get current RAVEN directory
ravenDir=findRAVENroot();

% All subdirectories, except .git and doc folders inside the RAVEN folder
subpath=strsplit(genpath(ravenDir),pathsep);
subpath=subpath(~cellfun(@isempty,subpath));
relativePath=cellfun(@(x) x(numel(ravenDir)+1:end),subpath,'UniformOutput',false);
subpath=subpath(~contains(relativePath,{'.git','doc'}));

% Write startup.m file
if isempty(userpath)
    error('RAVEN:badInput','MATLAB has no userpath folder. Set one with userpath(folder).');
end
startupFile=fullfile(userpath,'startup.m');
if overwrite
    fid=fopen(startupFile,'w');
else
    fid=fopen(startupFile,'a');
end
if fid==-1
    error('RAVEN:badInput','Cannot write to %s.',startupFile);
end
%One folder per line, with any quote in a folder name doubled
folders=strcat({''''},strrep(subpath,'''',''''''),{''''});
fprintf(fid,'\n%% RAVEN path\naddpath(%s);\n',strjoin(folders,[', ...' newline]));
fclose(fid);
end
