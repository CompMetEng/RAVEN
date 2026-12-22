function status = checkFunctionUniqueness(varargin)
% checkFunctionUniqueness
%   Checks whether RAVEN toolbox functions are unique across other
%   toolboxes and user-created functions on the MATLAB path.
%
% Name-Value Arguments
% --------------------
%   altDirs     char with alternative directories with functions, separated
%               by the path separator of the platform (';' on Windows, ':'
%               otherwise). Specified only when the function checks
%               directories other than the RAVEN toolbox.
%
% Output:
%   status      true if all functions are unique, otherwise false. Without
%               an output argument the function prints Pass or Fail.
%
% Usage: checkFunctionUniqueness()

p=parseRAVENargs(varargin, {'altDirs',[]});
altDirs=p.altDirs;

if isempty(altDirs)
    %Get the RAVEN path
    ravenDir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
    
    %Now getting all RAVEN functions recursively;
    temp_res1=dir([ravenDir '/*/*.m']);
    temp_res2=dir([ravenDir '/*/*/*.m']);
    
    ravenFunctions={temp_res1.name,temp_res2.name}';
else
    if ispc
        splitChar = ';';
    else
        splitChar = ':';
    end
    altDirs = strsplit(altDirs,splitChar)';
    ravenFunctions={};
    for i=1:numel(altDirs)
        temp_res=dir(fullfile(char(altDirs(i)),'*.m'));
        ravenFunctions = [ravenFunctions, temp_res.name];
    end
    ravenFunctions=ravenFunctions';
    ravenDir=altDirs;
end

%startup.m is not a normal function, any startup.m in the path should run
%during startup, so duplicate use of this name is fine
ravenFunctions=ravenFunctions(~ismember(ravenFunctions,'startup.m'));

%Getting all the paths added to Matlab
if ispc
    matlabPaths=regexp(path, ';', 'split')';
elseif isunix
    matlabPaths=regexp(path, ':', 'split')';
end

overlapPath={};
overlapFunctions={};

%The folders of the checked functions, without folders that only start with
%the same text, such as RAVEN_old next to RAVEN
isChecked=ismember(matlabPaths,ravenDir) | startsWith(matlabPaths,strcat(ravenDir,filesep));
for i=1:numel(matlabPaths)
    if ~isChecked(i)
        temp_res=dir([matlabPaths{i} '/*.m']);
        if ~isempty(temp_res)
            pathFunctions={temp_res.name}';
        else
            pathFunctions='';
        end
        if ~isempty(pathFunctions) && ~any(ismember('Contents.m',pathFunctions))
            isOverlap=ismember(ravenFunctions,pathFunctions);
            if any(isOverlap)
                overlapPath = [overlapPath, matlabPaths(i)];
                overlapFunctions = [overlapFunctions, {ravenFunctions(isOverlap)}];
            end
        end
    end
end

%Another RAVEN installation is spread over many folders
multiRaven=numel(unique(vertcat(cell(0,1),overlapFunctions{:})))>numel(ravenFunctions)/4;
otherRaven=struct('folder',{},'version',{});
if isempty(altDirs)
    otherRaven=findOtherRaven(ravenDir);
end
multiRaven=multiRaven || ~isempty(otherRaven);
if ~isempty(overlapPath) || multiRaven
        if nargout > 0
            status = false;
        else
            fprintf('Fail\n')
        end
    if multiRaven==true && isempty(altDirs)
        if isempty(otherRaven)
            found=strjoin(overlapPath,', ');
        else
            found=strjoin(strcat({'RAVEN '},{otherRaven.version},{' in '},{otherRaven.folder}),', ');
        end
        error('RAVEN:multipleVersions',['Another RAVEN version is on the MATLAB path: %s. ',...
               'Run checkRaven for the steps to keep one version on the path.'],found);
    else
        for i=1:numel(overlapPath)
            fprintf(['   Duplicate functions in ',regexprep(overlapPath{i},'(\\)','\\$1'),'\n']);
            fprintf(['     ' strjoin(overlapFunctions{i},'\n     ') '\n']);
        end
    fprintf('   Resolve conflicting functions to avoid unexpected behaviour\n');
    end
else
    if nargout > 0
        status = true;
    else
        fprintf('Pass\n')
    end
end
