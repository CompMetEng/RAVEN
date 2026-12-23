classdef tInstallation < RavenTestCase
% tInstallation  Tests for the setup/installation helpers in installation/.
%
%   addRavenToUserPath, removeRavenFromPath and updateDocumentation have
%   destructive / irreversible side effects (rewrite the user's startup.m,
%   remove RAVEN from the live path, regenerate the whole doc tree). They are
%   therefore only checked for existence here, not executed.

    methods (Test)

        function findRAVENrootReturnsInstallFolder(testCase)
            p = findRAVENroot();
            testCase.verifyTrue(isfolder(p));
            testCase.verifyTrue(exist(fullfile(p,'src','installation','findRAVENroot.m'),'file')==2);
        end

        function findRAVENrootSurvivesClearAndRepeatCalls(testCase)
            % The resolved path is cached for the session (findRAVENroot is
            % called on every solver invocation, so re-reading the
            % preference from disk every time is wasteful). Repeated calls
            % must keep returning the same root, and it must still resolve
            % correctly after being cleared, which is what checkRaven
            % does when the RAVEN.ravenPath preference changes.
            p1 = findRAVENroot();
            p2 = findRAVENroot();
            testCase.verifyEqual(p2, p1);
            clear('findRAVENroot');
            p3 = findRAVENroot();
            testCase.verifyEqual(p3, p1);
        end

        function checkRavenReturnsVersion(testCase)
            [~, currVer] = evalc('checkRaven(false, false)');
            testCase.verifyNotEmpty(currVer);
        end

        function checkInstallationWarnsAndForwards(testCase)
            % checkRaven itself issues other warnings during its checks (e.g.
            % SBML id-prefixing), which would overwrite lastwarn before it
            % could be inspected here. verifyWarning tracks every warning
            % issued during the call, not just the most recent one.
            testCase.verifyWarning(@() evalc('checkInstallation(false, false)'), 'RAVEN:deprecated');
            [~, currVer] = evalc('checkInstallation(false, false)');
            testCase.verifyNotEmpty(currVer);
        end

        function checkFunctionUniquenessRuns(testCase)
            [~, status] = evalc('checkFunctionUniqueness()');
            testCase.verifyTrue(islogical(status) || isnumeric(status));
        end

        function fetchToolboxAssetChecksDownloads(testCase)
            % A small published asset is downloaded and matches the
            % checksum of the toolbox-assets manifest; a second call reuses
            % the file.
            d = tempname;
            cleanup = onCleanup(@() rmdir(d, 's'));
            p = fetchToolboxAsset(d, 'transporters-2026-07-01', 'tcdb_substrates.tsv');
            testCase.verifyTrue(isfile(p));
            testCase.verifyFalse(isfile([p '.part']));
            info = dir(p);
            testCase.verifyEqual(info.bytes, 219635);
            testCase.verifyEqual(fetchToolboxAsset(d, 'transporters-2026-07-01', 'tcdb_substrates.tsv'), p);
        end

        function addRavenToUserPathExists(testCase)
            testCase.verifyEqual(exist('addRavenToUserPath','file'), 2);
        end

        function removeRavenFromPathExists(testCase)
            testCase.verifyEqual(exist('removeRavenFromPath','file'), 2);
        end

        function updateDocumentationExists(testCase)
            testCase.verifyEqual(exist('updateDocumentation','file'), 2);
        end


        function addRavenToUserPathWritesStartupFile(testCase)
            % A stub of userpath returns a temporary folder, so that the settings
            % and the startup.m of the user stay as they are.
            d = tempname; mkdir(d);
            cleanup = onCleanup(@() rmdir(d, 's'));
            fid = fopen(fullfile(d, 'userpath.m'), 'w');
            fprintf(fid, 'function p=userpath(varargin)\np=''%s'';\nend\n', d);
            fclose(fid);
            fid = fopen(fullfile(d, 'startup.m'), 'w');
            fprintf(fid, 'x=1;');
            fclose(fid);
            ws = warning('off', 'all');
            oldPath = addpath(d);
            cleanup2 = onCleanup(@() path(oldPath));
            addRavenToUserPath('overwrite', false);
            clear cleanup2
            warning(ws);
            txt = fileread(fullfile(d, 'startup.m'));
            testCase.verifyTrue(startsWith(txt, 'x=1;'));
            testCase.verifySubstring(txt, ['''' fullfile(testCase.ravenRoot,'src','io') '''']);
            testCase.verifySubstring(txt, ['''' fullfile(testCase.ravenRoot,'src','utils') '''']);
            testCase.verifyFalse(contains(txt, fullfile(testCase.ravenRoot,'docs')));
            msgs = checkcode(fullfile(d, 'startup.m'), '-id');
            testCase.verifyFalse(any(strcmp({msgs.id}, 'SYNER')));
        end

        function checkFunctionUniquenessChecksFolderWithSimilarName(testCase)
            % RAVEN_old starts with the name of the checked folder, but is another
            % folder.
            d = tempname;
            cleanup = onCleanup(@() rmdir(d, 's'));
            folders = {fullfile(d, 'RAVEN'), fullfile(d, 'RAVEN_old')};
            for i = 1:2
                mkdir(folders{i});
                fid = fopen(fullfile(folders{i}, 'ravenDuplicateTestFunction.m'), 'w');
                fprintf(fid, 'function ravenDuplicateTestFunction()\nend\n');
                fclose(fid);
            end
            oldPath = addpath(folders{:});
            cleanup2 = onCleanup(@() path(oldPath));
            evalc('status = checkFunctionUniqueness(folders{1});');
            clear cleanup2
            testCase.verifyFalse(status);
        end

        function checkFunctionUniquenessFindsSecondInstallation(testCase)
            % The functions of another RAVEN version are spread over folders that
            % each have only a small part of them.
            d = tempname;
            cleanup = onCleanup(@() rmdir(d, 's'));
            ws = warning('off', 'all');
            cleanup2 = onCleanup(@() warning(ws));
            oldPath = path;
            cleanup3 = onCleanup(@() path(oldPath));
            for folder = {'manipulation','analysis','queries'}
                mkdir(fullfile(d, folder{1}));
                copyfile(fullfile(testCase.ravenRoot, 'src', folder{1}, '*.m'), fullfile(d, folder{1}));
                addpath(fullfile(d, folder{1}), '-end');
            end
            testCase.verifyError(@() checkFunctionUniqueness(), ?MException);
            clear cleanup3
        end

        function removeRavenFromPathRemovesAllFolders(testCase)
            % A stub of savepath keeps the saved path of the user. The path of the
            % session is restored before the checks.
            d = tempname; mkdir(d);
            cleanup = onCleanup(@() rmdir(d, 's'));
            fid = fopen(fullfile(d, 'savepath.m'), 'w');
            fprintf(fid, 'function notSaved=savepath(varargin)\nnotSaved=0;\nend\n');
            fclose(fid);
            ws = warning('off', 'all');
            oldPath = addpath(d);
            cleanup2 = onCleanup(@() path(oldPath));
            removeRavenFromPath();
            folders = strsplit(path, pathsep);
            path(oldPath);
            warning(ws);
            root = testCase.ravenRoot;
            testCase.verifyFalse(any(strcmp(folders, root) | startsWith(folders, [root filesep])));
            testCase.verifyTrue(any(strcmp(folders, d)));
        end

        function reportsRaven2OnThePath(testCase)
            % Only one folder of RAVEN 2 is on the path; its root is found.
            [old, restore] = raven2OnPath(testCase); %#ok<ASGLU>
            others = findOtherRaven();
            testCase.verifyEqual({others.folder}, {old});
            testCase.verifyEqual({others.version}, {'2.11.4'});
            testCase.verifyError(@() evalc('checkFunctionUniqueness()'), 'RAVEN:multipleVersions');
            removeRavenFromPath(old);
            testCase.verifyEmpty(findOtherRaven());
            testCase.verifyEqual(exist('solveLP','file'), 2);
            testCase.verifyError(@() removeRavenFromPath(old), 'RAVEN:badInput');
        end

        function checkRavenNamesRaven2AndHowToRemoveIt(testCase)
            % The report comes before the error at the end of checkRaven, so the
            % output is read from a diary.
            [old, restore] = raven2OnPath(testCase); %#ok<ASGLU>
            log = [tempname '.txt'];
            testCase.addTeardown(@() delete(log));
            diary(log);
            try
                checkRaven(false, 'none');
                id = '';
            catch ME
                id = ME.identifier;
            end
            diary('off');
            testCase.verifyEqual(id, 'RAVEN:multipleVersions');
            txt = fileread(log);
            testCase.verifySubstring(txt, 'RAVEN 2.11.4 is also on the path');
            testCase.verifySubstring(txt, 'GECKO 3 needs RAVEN 2');
            % The way to RAVEN 3 is printed before the way back to RAVEN 2
            keep3 = strfind(txt, ['removeRavenFromPath(''' old ''')']);
            keep2 = strfind(txt, ['removeRavenFromPath(''' testCase.ravenRoot ''')']);
            testCase.verifyNumElements(keep3, 1);
            testCase.verifyNumElements(keep2, 1);
            testCase.verifyLessThan(keep3, keep2);
            testCase.verifySubstring(txt, ['cd(''' fullfile(old,'installation') ''')']);
        end

        function startupHintNeedsTheWholeFolderName(testCase)
            % startup.m names a folder that only starts with the name of the RAVEN 2
            % folder, and then the RAVEN 2 folder itself.
            [old, restore] = raven2OnPath(testCase); %#ok<ASGLU>
            d = fullfile(fileparts(old), 'stubs');
            writeFile(fullfile(d,'userpath.m'), sprintf('function p=userpath(varargin)\np=''%s'';\nend\n', d));
            writeFile(fullfile(d,'startup.m'), sprintf('addpath(''%s'');\n', [old '3']));
            testCase.verifyFalse(contains(checkRavenOutput(testCase), 'Delete the lines'));
            writeFile(fullfile(d,'startup.m'), sprintf('addpath(genpath(''%s''));\n', old));
            testCase.verifySubstring(checkRavenOutput(testCase), 'Delete the lines');
        end

        function checkRavenReportsAPathThatIsNotSaved(testCase)
            [old, restore] = raven2OnPath(testCase); %#ok<ASGLU>
            d = fullfile(fileparts(old), 'stubs');
            writeFile(fullfile(d,'userpath.m'), sprintf('function p=userpath(varargin)\np=''%s'';\nend\n', d));
            writeFile(fullfile(d,'savepath.m'), sprintf('function notSaved=savepath(varargin)\nnotSaved=1;\nend\n'));
            clear('savepath');
            testCase.verifySubstring(checkRavenOutput(testCase), 'run addRavenToUserPath');
            warning('on', 'RAVEN:pathNotSaved');
            testCase.verifyWarning(@() removeRavenFromPath(old), 'RAVEN:pathNotSaved');
        end

        function checkRavenStopsWithRaven2InItsFolder(testCase)
            % Copy checkRaven to a folder that also holds RAVEN 2, in the root or in a
            % subfolder.
            for sub = {'', 'RAVEN2'}
                d = tempname;
                testCase.addTeardown(@() rmdir(d, 's'));
                mkdir(fullfile(d, sub{1}, 'installation'));
                copyfile(fullfile(testCase.ravenRoot,'checkRaven.m'), d);
                writeFile(fullfile(d,sub{1},'installation','checkInstallation.m'), sprintf('%% RAVEN\n'));
                before = path;
                old = cd(d);
                back = onCleanup(@() cd(old));
                testCase.verifyError(@() evalc('checkRaven(false,''none'')'), 'RAVEN:mixedInstallation');
                clear back
                testCase.verifyEqual(path, before);
            end
        end

        function findRAVENrootIgnoresThePreferenceOfAnotherVersion(testCase)
            [old, restore] = raven2OnPath(testCase); %#ok<ASGLU>
            hadPref = ispref('RAVEN','ravenPath');
            if hadPref
                stored = getpref('RAVEN','ravenPath');
                testCase.addTeardown(@() setpref('RAVEN','ravenPath',stored));
            else
                testCase.addTeardown(@() rmpref('RAVEN','ravenPath'));
            end
            setpref('RAVEN','ravenPath',old);
            clear('findRAVENroot');
            testCase.verifyEqual(findRAVENroot(), testCase.ravenRoot);
        end

        function removeRavenFromPathKeepsItselfInsideTheOtherFolder(testCase)
            % The folder above this RAVEN also holds a folder on the path.
            [~, restore] = raven2OnPath(testCase); %#ok<ASGLU>
            above = fileparts(testCase.ravenRoot);
            other = tempname(above);
            mkdir(other);
            testCase.addTeardown(@() rmdir(other, 's'));
            addpath(other);
            removeRavenFromPath(above);
            folders = strsplit(path, pathsep);
            testCase.verifyFalse(any(strcmp(folders, other)));
            testCase.verifyEqual(exist('solveLP','file'), 2);
        end

        function findOtherRavenFindsNoneWithOneInstallation(testCase)
            testCase.verifyEmpty(findOtherRaven());
        end

        function findOtherRavenIgnoresOtherToolboxes(testCase)
            folder = fullfile(tempname, 'OTHER');
            mkdir(fullfile(folder, 'installation'));
            testCase.addTeardown(@() rmdir(fileparts(folder), 's'));
            fid = fopen(fullfile(folder, 'installation', 'checkInstallation.m'), 'w');
            fprintf(fid, 'function checkInstallation()\nend\n');
            fclose(fid);
            oldPath = addpath(folder);
            restore = onCleanup(@() path(oldPath)); %#ok<NASGU>
            testCase.verifyEmpty(findOtherRaven());
        end

        function addRavenToUserPathKeepsOtherLines(testCase)
            folder = tempname; mkdir(folder);
            stubs = tempname; mkdir(stubs);
            testCase.addTeardown(@() rmdir(folder, 's'));
            testCase.addTeardown(@() rmdir(stubs, 's'));
            fid = fopen(fullfile(stubs, 'userpath.m'), 'w');
            fprintf(fid, 'function p=userpath(varargin)\np=''%s'';\nend\n', folder);
            fclose(fid);
            startupFile = fullfile(folder, 'startup.m');
            fid = fopen(startupFile, 'w'); fprintf(fid, 'x = 1;\n'); fclose(fid);
            addpath(stubs); testCase.addTeardown(@() rmpath(stubs));
            addRavenToUserPath();
            addRavenToUserPath();
            content = fileread(startupFile);
            testCase.verifySubstring(content, 'x = 1;');
            testCase.verifyEqual(count(content, '% RAVEN path'), 1);
        end
    end
end

function txt = checkRavenOutput(testCase)
% Output of checkRaven when it ends with an error, read from a diary
log = [tempname '.txt'];
testCase.addTeardown(@() delete(log));
diary(log);
try
    checkRaven(false, 'none');
catch
end
diary('off');
txt = fileread(log);
end

function writeFile(file, txt)
fid = fopen(file, 'w');
fprintf(fid, '%s', txt);
fclose(fid);
end

function [old, restore] = raven2OnPath(testCase)
% Add one folder of an installation with the layout of RAVEN 2 to the path, and
% a stub of savepath that keeps the saved path of the user. The path is
% restored when restore is cleared.
top = tempname;
old = fullfile(top, 'RAVEN');
stubs = fullfile(top, 'stubs');
files = {fullfile(old,'core','oldFunction.m'), 'function oldFunction()\nend\n'
    fullfile(old,'installation','checkInstallation.m'), 'function checkInstallation()\n%% Check the RAVEN installation\nend\n'
    fullfile(old,'version.txt'), '2.11.4\n'
    fullfile(stubs,'savepath.m'), 'function notSaved=savepath(varargin)\nnotSaved=0;\nend\n'};
for i = 1:size(files,1)
    [~,~] = mkdir(fileparts(files{i,1}));
    fid = fopen(files{i,1}, 'w');
    fprintf(fid, files{i,2});
    fclose(fid);
end
testCase.addTeardown(@() rmdir(top, 's'));
ws = warning('off', 'all');
oldPath = addpath(stubs, fullfile(old,'core'));
restore = onCleanup(@() cellfun(@feval, {@() path(oldPath), @() warning(ws)}));
end
