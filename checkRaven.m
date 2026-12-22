function [currVer, installType] = checkRaven(developMode, checkBinaries)
% checkRaven  Check the RAVEN installation and set up the MATLAB path.
%
%   Reports the installation type and RAVEN version, adds RAVEN to the
%   MATLAB path, downloads the binaries that RAVEN needs (HiGHS, libSBML and
%   the polytope sampler solver for this platform, those that are not yet
%   present), tests them, tests model import and export and the LP solvers,
%   and checks for functions with overlapping names between RAVEN and other
%   toolboxes or user-defined functions on the MATLAB path. Another RAVEN
%   installation on the path, for example RAVEN 2, is reported with the way to
%   remove it, and raises an error at the end of the checks. A binary that
%   cannot be downloaded or does not work gives a warning with the ways to
%   get it, not an error.
%
%   This function runs before RAVEN is on the MATLAB path. It therefore
%   calls no other RAVEN function until it has added RAVEN to the path, and
%   it parses its arguments without parseRAVENargs.
%
% Parameters
% ----------
%   developMode     'versionOnly' to return the version in currVer without
%                   any further installation check or test. Any other
%                   value runs all checks. Default false.
%   checkBinaries   'default' (or true) downloads and tests HiGHS, libSBML
%                   and the polytope solver. 'full' downloads all binaries
%                   for this platform (see downloadRavenBinaries: also the
%                   GLPK and SCIP interfaces, the OpenMP polytope solver,
%                   the KEGG data, BLAST+, DIAMOND and HMMER).
%                   'none' (or false) neither downloads nor tests binaries.
%                   Default 'default'.
%
% Output:
%   currVer         current RAVEN version
%   installType     how RAVEN is installed
%                   0:  via git (a .git folder is found)
%                   1:  as MATLAB Add-On
%                   2:  direct download of a ZIP file
%                   The values correspond to the installation types
%                   Advanced (0), Easy (1) and Medium (2) described at
%                   https://raven-docs.readthedocs.io/en/latest/installation/raven.html
%
% Usage: [currVer, installType] = checkRaven(developMode, checkBinaries)

if nargin < 1 || isempty(developMode)
    developMode = false;
end
if nargin < 2 || isempty(checkBinaries)
    checkBinaries = 'default';
end
if islogical(checkBinaries) || isnumeric(checkBinaries)
    if checkBinaries; binaryMode = 'default'; else; binaryMode = 'none'; end
elseif any(strcmp(checkBinaries,{'default','full','none'}))
    binaryMode = checkBinaries;
else
    error('checkBinaries must be true, false, ''default'', ''full'' or ''none''');
end

if ischar(developMode) && strcmp(developMode,'versionOnly')
    versionOnly = true;
else
    versionOnly = false;
end

%Get the RAVEN path. checkRaven.m sits in the RAVEN root.
[ST, I]=dbstack('-completenames');
[ravenDir,~,~]=fileparts(ST(I).file);

installType = 2; % If neither git nor add-on, then ZIP was downloaded
addList = matlab.addons.installedAddons;
if isfolder(fullfile(ravenDir,'.git'))
    installType = 0;
elseif any(strcmp(addList.Name,'RAVEN Toolbox'))
    installType = 1;
end

% Do not print first few lines if only version should be reported
if ~versionOnly
    fprintf('\n*** THE RAVEN TOOLBOX ***\n\n');
    %Print the RAVEN version if it is not the development version
    fprintf(myStr(' > Installation type',40));
    switch installType
        case 0
            fprintf('Advanced (via git)\n');
        case 1
            fprintf('Easy (as MATLAB Add-On)\n');
        case 2
            fprintf('Medium (as downloaded ZIP file)\n');
    end
    fprintf(myStr(' > Installing from location',40));
    fprintf('%s\n',ravenDir)
    fprintf(myStr(' > Checking RAVEN release',40));
end
                       
if exist(fullfile(ravenDir,'version.txt'), 'file') == 2
    currVer = fgetl(fopen(fullfile(ravenDir,'version.txt')));
    fclose('all');
    if ~versionOnly
        fprintf([currVer '\n']);
        try
            newVer=strtrim(webread('https://raw.githubusercontent.com/CompMetEng/RAVEN/main/version.txt'));
            newVerNum=str2double(strsplit(newVer,'.'));
            currVerNum=str2double(strsplit(currVer,'.'));
            for i=1:3
                if currVerNum(i)<newVerNum(i)
                    fprintf(myStr('   > Latest RAVEN release available',40))
                    printOrange([newVer,'\n'])
                    switch installType
                        case 0
                            printOrange('     Run git pull in your favourite git client\n')
                            printOrange('     to get the latest RAVEN release\n');
                        case 1
                            printOrange(myStr('     Instructions on how to upgrade',40))
                            fprintf('<a href="https://raven-docs.readthedocs.io/en/latest/installation/raven.html#upgrade">here</a>\n');
                        case 2
                            printOrange(myStr('     Instructions on how to upgrade',40))
                            fprintf('<a href="https://raven-docs.readthedocs.io/en/latest/installation/raven.html#upgrade">here</a>\n');                            
                    end
                    break
                elseif i==3
                    fprintf('   > You are running the latest RAVEN release\n');
                end
            end
        catch
            fprintf(myStr('   > Checking for latest RAVEN release',40))
            printOrange('Fail\n');
            printOrange('     Cannot reach GitHub for release info\n');
        end
    end
else
    currVer = 'develop';
    if ~versionOnly; fprintf('DEVELOPMENT\n'); end
end
if strcmp(developMode,'versionOnly')
    return;
end

fprintf(myStr(' > Checking MATLAB release',40))
fprintf([version('-release') '\n'])
fprintf(myStr(' > Checking system architecture',40))
fprintf([computer('arch'),'\n'])

fprintf(myStr(' > Set RAVEN in MATLAB path',40))
subpath=regexp(genpath(ravenDir),pathsep,'split'); %List all subdirectories
relativePath=strrep(subpath,ravenDir,''); %the folder that holds RAVEN can have any name
pathsToKeep=~contains(relativePath,{'.git','doc'});
try
    addpath(strjoin(subpath(pathsToKeep),pathsep));
    fprintf('Pass\n');
    fprintf(myStr(' > Save MATLAB path',40))
    try
        savepath
        fprintf('Pass\n')   
    catch
        printOrange('Fail\n')
        fprintf(['   You might have to rerun checkRaven again\n'...
                 '   next time you start up MATLAB\n'])        
    end
catch
    printOrange('Fail\n')
end
fprintf(myStr(' > Store RAVEN path as MATLAB pref',40))
try
    setpref('RAVEN','ravenPath',ravenDir);
    clear('findRAVENroot'); % drop its cached path, in case one is already set for this session
    fprintf('Pass\n');
catch
    printOrange('Fail\n')
end

%Another RAVEN installation, such as RAVEN 2, has functions with the same names
fprintf(myStr(' > Checking for other RAVEN versions',40))
others = findOtherRaven(ravenDir);
if isempty(others)
    fprintf('Pass\n')
else
    printOrange('Fail\n')
    reportOtherRaven(others)
end

if isunix
    fprintf(myStr('   > Make binaries executable',40))
    status = makeBinaryExecutable(ravenDir);
    if status == 0
        fprintf('Pass\n')
    else
        printOrange('Fail\n')
    end
end

%Download the binaries that RAVEN needs, then test them
fprintf('\n=== Binaries ===\n');
if strcmp(binaryMode,'none')
    printOrange('    Skipping download and check of binaries\n')
    if isempty(which('raven_sbml.TranslateSBML'))
        printOrange('    Model import and export need the libSBML files, which are downloaded on first use\n')
    end
else
    if strcmp(binaryMode,'full')
        items = {'full'};
        fprintf(' > Downloading all binaries for %s (those that are missing)\n',computer('arch'))
    else
        items = {'highs','libsbml','polytope'};
        fprintf(' > Downloading the default binaries for %s (those that are missing)\n',computer('arch'))
        fprintf('   Run checkRaven(false,''full'') to get all binaries\n')
    end
    result = struct('item',items,'ok',false,'folder','','message','');
    try
        result = downloadRavenBinaries(items);
    catch ME
        printOrange(['    The download failed: ' ME.message '\n']);
    end
    for i = 1:numel(result)
        fprintf(myStr(['   > ' result(i).item],40))
        if result(i).ok
            fprintf('Pass (%s)\n',strrep(result(i).folder,[ravenDir filesep],''))
        else
            printOrange('Fail\n')
            fprintf('     %s\n',result(i).message)
        end
    end
    failed = {result(~[result.ok]).item};
    if ~isempty(failed)
        printOrange(sprintf(['    Not all binaries could be provided (%s). RAVEN works only partly without them.\n' ...
            '    You can (a) run downloadRavenBinaries with the item names, once you are online,\n' ...
            '    (b) download the ZIP of the item from https://github.com/CompMetEng/toolbox-assets/releases\n' ...
            '    and unpack it in the folder RAVEN/src/external, or (c) install RAVEN from the full package\n' ...
            '    (RAVEN-<version>-full.zip) attached to each RAVEN release, which holds all binaries.\n'], strjoin(failed,', ')));
    end
    fprintf(' > Testing the binaries\n')
    if ~reportCheck('   > HiGHS (callhighs)', @() testHighs())
        fprintf('     RAVEN uses HiGHS when Gurobi is not available\n')
    end
    if ~reportCheck('   > Polytope sampler (sampleCRHMC)', @() testPolytope())
        fprintf('     This is needed to run sampleCRHMC(), the default random sampler\n')
    end
end

%Check the model import and export formats
fprintf('\n=== Model import and export ===\n');
fprintf(myStr(' > Checking libSBML version',40))
model = [];
% importModel and exportModel download libSBML if it is not present
skipSBML = strcmp(binaryMode,'none') && isempty(which('raven_sbml.TranslateSBML'));
if skipSBML
    printOrange('Not installed\n')
else
    try
        evalc('model = importModel(fullfile(ravenDir,''tutorials'',''data'',''empty.xml''));');
        try
            libSBMLver = raven_sbml.OutputSBML(); % Only works in libSBML 5.17.0+
            fprintf([libSBMLver.libSBML_version_string '\n']);
        catch
            printOrange('Fail\n')
            fprintf('   The libSBML version could not be read\n');
        end
    catch
        printOrange('Fail\n')
        fprintf(['   The libSBML files are missing or do not work on this system.\n' ...
                 '   Run downloadRavenBinaries(''libsbml''), or unpack the libsbmlmex ZIP of\n' ...
                 '   https://github.com/CompMetEng/toolbox-assets/releases in RAVEN/src/external/libSBML\n']);
    end
end

% Import and export the small "empty" model directly, which is much faster
% than running the full importExportTests test case. A temporary folder
% holds the exported files and is removed afterwards.
fprintf(' > Checking model import and export\n')
tmpDir = tempname; mkdir(tmpDir);

fprintf(myStr('   > Import SBML format',40))
if skipSBML
    printOrange('Not installed\n')
    fprintf(myStr('   > Export SBML format',40))
    printOrange('Not installed\n')
    model = readYAMLmodel(fullfile(ravenDir,'tutorials','data','empty.yml'));
else
    if ~isempty(model)
        fprintf('Pass\n')
    else
        printOrange('Fail\n')
    end
    reportCheck('   > Export SBML format', @() exportModel(model, fullfile(tmpDir,'model.xml')));
end
reportCheck('   > Import YAML format', @() readYAMLmodel(fullfile(ravenDir,'tutorials','data','empty.yml')));
reportCheck('   > Export YAML format', @() writeYAMLmodel(model, fullfile(tmpDir,'model.yml')));

reportCheck('   > Export Excel format', @() exportToExcelFormat(model, fullfile(tmpDir,'model.xlsx')));

rmdir(tmpDir,'s');

fprintf('\n=== Model solvers ===\n');
fprintf(' > Checking for LP solvers\n')

% Solve a minimal feasible LP with each solver to verify it is functional.
% This is much faster than running the full solverTests test case.
testModel.rxns = {'r1';'r2'};
testModel.mets = {'a'};
testModel.S    = sparse([1 -1]);
testModel.lb   = [0; 0];
testModel.ub   = [1; 1000];
testModel.rev  = [0; 0];
testModel.c    = [0; 1];
testModel.b    = 0;

% Order of preference when no solver is stored or the stored one does not
% work: gurobi > highs > glpk > scip > cobra
solvers  = {'gurobi','highs','glpk','scip','cobra'};
solverOK = false(1,numel(solvers));
% The stored solver is read before the tests, which change the solver of this session
oldSolver = '';
try oldSolver = getpref('RAVEN','solver'); catch; end
for i = 1:numel(solvers)
    % HiGHS is downloaded for the default check, and every solver for the full check
    allowDownload = strcmp(binaryMode,'full') || (strcmp(binaryMode,'default') && strcmp(solvers{i},'highs'));
    if ~allowDownload && ~solverInterfaceFound(solvers{i})
        fprintf(myStr(['   > ' solvers{i}],40))
        printOrange('Not installed\n')
        continue
    end
    solverOK(i) = reportCheck(['   > ' solvers{i}], @() testSolver(solvers{i}, testModel));
end

fprintf(myStr(' > Set RAVEN solver',40))
solverIdx = find(strcmp(oldSolver, solvers));
if ~isempty(solverIdx) && solverOK(solverIdx)
    fprintf([oldSolver ' (stored)\n'])
    setRavenSolver(oldSolver);
elseif any(solverOK)
    newSolver = solvers{find(solverOK,1)};
    fprintf([newSolver '\n'])
    setRavenSolver(newSolver);
else
    fprintf('None, no functional solvers\n')
    global RAVENSOLVER %#ok<TLEV>
    RAVENSOLVER = '';
    fprintf('    HiGHS should be working, run downloadRavenBinaries(''highs'') to get its files\n')
end

fprintf('\n=== Homology search executables ===\n');
tools = {'BLAST+','blast+','blastp','-version','getBlast()';
         'DIAMOND','diamond','diamond','version','getDiamond()';
         'HMMER','hmmer','hmmsearch','-h','getKEGGModelFromHomology() with a FASTA file as input'};
for i = 1:size(tools,1)
    if isempty(binaryPath(ravenDir,tools{i,2},tools{i,3}))
        fprintf(myStr([' > Checking ' tools{i,1}],40))
        printOrange('Not installed\n')
        fprintf('   This is needed to run %s, which downloads it on first use\n',tools{i,5})
    elseif ~reportCheck([' > Checking ' tools{i,1}], @() testBinary(ravenDir,tools{i,2},tools{i,3},tools{i,4}))
        fprintf('   This is needed to run %s\n',tools{i,5})
    end
end

fprintf('\n=== Compatibility ===\n');
fprintf(myStr(' > Checking function uniqueness',40))
checkFunctionUniqueness();

fprintf('\n*** checkRaven complete ***\n');
end

function reportOtherRaven(others)
% Print each other RAVEN installation on the path with the way to remove it
startupText = '';
startupFile = '';
if ~isempty(userpath)
    startupFile = fullfile(userpath,'startup.m');
    if isfile(startupFile)
        startupText = fileread(startupFile);
    end
end
for i = 1:numel(others)
    folder = others(i).folder;
    fprintf('     RAVEN %s is also on the MATLAB path:\n       %s\n',others(i).version,folder)
    fprintf('     Its functions can conflict with those of this version. Remove it:\n')
    if contains(folder,'MATLAB Add-Ons')
        fprintf('       Uninstall the RAVEN Toolbox with this version in the Add-On Manager\n')
    else
        fprintf('       removeRavenFromPath(''%s'')\n',strrep(folder,'''',''''''))
    end
    if contains(startupText,folder)
        fprintf('     Also remove the lines with this folder from %s,\n',startupFile)
        fprintf('     which add it each time that MATLAB starts\n')
    end
end
fprintf('     Then restart MATLAB and run checkRaven again\n')
end

function testHighs()
% Read the HiGHS version; error if the MEX file does not load.
v = callhighs("ver"); %#ok<NASGU>
end

function testPolytope()
% Sample a small flux polytope with two degrees of freedom; error if the
% compiled solver does not load or does not return samples.
m.rxns = {'in';'r2';'r3';'out2';'out3'};
m.mets = {'a';'b';'c'};
m.S    = sparse([1 -1 -1 0 0; 0 1 0 -1 0; 0 0 1 0 -1]);
m.lb   = zeros(5,1);
m.ub   = 10*ones(5,1);
m.b    = zeros(3,1);
m.c    = zeros(5,1);
m.rev  = zeros(5,1);
s = sampleCRHMC(m,'nSamples',20,'runParallel',false);
if isempty(s) || ~all(isfinite(s(:)))
    error('The polytope sampler returned no samples');
end
end

function found = solverInterfaceFound(solver)
% true if the MATLAB interface of the solver can be found without a download
switch solver
    case 'gurobi'
        found = ~isempty(which('gurobi'));
    case 'highs'
        found = ~isempty(which('callhighs'));
    case 'glpk'
        found = ~isempty(which('glpkcc'));
    case 'scip'
        found = ~isempty(which('scip'));
    otherwise
        found = true;
end
end

function testSolver(solver, model)
% Set the RAVEN solver and solve a trivial LP; error if it does not return
% an optimal solution.
setRavenSolver(solver, 'persist', false);
sol = solveLP(model, 0);
if ~(isfield(sol,'stat') && sol.stat == 1)
    error('Solver %s did not return an optimal solution', solver);
end
end

function binPath = binaryPath(ravenDir, tool, binName)
% Path of a homology search executable: in src/external or, when that folder
% was not writable, in a folder on the MATLAB path. Empty if not installed.
if ispc
    binEnd = '.exe'; % native Windows builds (toolbox-assets windows-x86_64 ZIPs)
elseif ismac
    binEnd = '.mac';
else
    binEnd = '';
end
binPath = fullfile(ravenDir,'src','external',tool,[binName binEnd]);
if ~isfile(binPath)
    binPath = which([binName binEnd]);
end
end

function testBinary(ravenDir, tool, binName, versionArg)
% Run a binary with versionArg to confirm it executes; error if not.
binPath = binaryPath(ravenDir, tool, binName);
if isempty(binPath)
    error('%s is not installed', binName);
end
[status,~] = system(['"' binPath '" ' versionArg]);
if status ~= 0
    error('%s did not execute (exit status %d)', binName, status);
end
end

function ok = reportCheck(label, fcn)
% Print label, run fcn (a function handle) with its output suppressed, and
% report Pass/Fail. Returns true on success.
assert(isa(fcn,'function_handle'));
fprintf(myStr(label,40));
try
    evalc('fcn()');
    ok = true;
    fprintf('Pass\n');
catch
    ok = false;
    printOrange('Fail\n');
end
end

function str = myStr(InputStr,len)
str=InputStr;
lenDiff = len - length(str);
if lenDiff < 0
    warning('String too long');
else
    str = [str blanks(lenDiff)];
end
end

function status = makeBinaryExecutable(ravenDir)
% This function is required to run when RAVEN is downloaded as MATLAB
% Add-On, in which case the file permissions are not correctly set. It makes
% the executables of the homology search tools and all MEX files in
% src/external executable (files that are downloaded later are set by
% downloadRavenBinaries).
if ispc
    status = 0; % No need to run on Windows
    return;
end
binDir = fullfile(ravenDir,'src','external');
files = dir(fullfile(binDir,'**','*.mex*'));
toolFolders = {'blast+','diamond','hmmer'};
for i = 1:numel(toolFolders)
    files = [files; dir(fullfile(binDir,toolFolders{i},'*'))]; %#ok<AGROW>
end
files = files(~[files.isdir]);

status = 0;
for i = 1:numel(files)
    f = fullfile(files(i).folder,files(i).name);
    [st,cmdout] = system(['chmod +x "' f '"']);
    if st ~= 0
        status = st;
        warning('Failed to make %s executable: %s ',f,strip(cmdout))
    end
end
end

function printOrange(stringToPrint)
% printOrange
%   Duplicate of RAVEN/core/printOrange is also kept here, as this function
%   should be able to run before adding RAVEN to the MATLAB path.
try useDesktop = usejava('desktop'); catch, useDesktop = false; end
if useDesktop
    fprintf(['[\b' stringToPrint,']\b'])
else
    fprintf(stringToPrint)
end
end
