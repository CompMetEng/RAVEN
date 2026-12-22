classdef tBinaries < matlab.unittest.TestCase
% tBinaries  On-demand download of RAVEN's external binaries from toolbox-assets.
%
%   Validates downloadRavenBinaries on the current platform: each tool is
%   fetched into software/<tool>/, the executable is present, and (for the CLI
%   tools) it actually runs. On macOS, running the downloaded binary also
%   confirms the Gatekeeper quarantine attribute was cleared.
%
%   Exercised on Linux and macOS by the "binary-tests" CI job. Requires network
%   access to https://github.com/CompMetEng/toolbox-assets .

    methods (Test)
        function blast(testCase)
            testCase.fetchAndRun('blast+', 'blastp', '-version');
            testCase.verifyTrue(isfile(testCase.binPath('blast+','makeblastdb')), ...
                'makeblastdb not found after download');
        end

        function diamond(testCase)
            testCase.fetchAndRun('diamond', 'diamond', 'version');
        end

        function hmmer(testCase)
            testCase.fetchAndRun('hmmer', 'hmmsearch', '-h');
        end

        function unknownItemRaisesError(testCase)
            testCase.verifyError(@() downloadRavenBinaries('notanitem'), 'RAVEN:downloadRavenBinaries:unknown');
        end

        function presentItemIsNotDownloaded(testCase)
            % A file that is where the item belongs counts as installed; the function does not use the network
            [d, ~] = testCase.useFolder();
            mkdir(fullfile(d, 'highs'));
            testCase.touch(fullfile(d, 'highs', ['highsmex.' mexext]));
            res = downloadRavenBinaries('highs');
            testCase.verifyTrue(res.ok);
            testCase.verifyEqual(res.item, 'highs');
            testCase.verifyEqual(res.folder, fullfile(d, 'highs'));
        end

        function bundleIsUnpackedIntoItsFolder(testCase)
            % A bundle that is already in the folder is unpacked and removed; no download is needed
            [d, plat] = testCase.useFolder();
            testCase.makeBundle(d, ['libsbmlmex-5.22.0-' plat '.zip'], {fullfile('+raven_sbml', ['TranslateSBML.' mexext])});
            res = downloadRavenBinaries('libsbml');
            testCase.verifyTrue(res.ok, res.message);
            testCase.verifyTrue(isfile(fullfile(d, 'libSBML', '+raven_sbml', ['TranslateSBML.' mexext])));
            testCase.verifyFalse(isfile(fullfile(d, ['libsbmlmex-5.22.0-' plat '.zip'])), 'the ZIP is deleted after unpacking');
        end

        function bundleWithoutTheExpectedFileFailsWithoutError(testCase)
            [d, plat] = testCase.useFolder();
            testCase.makeBundle(d, ['highsmex-1.15.1-' plat '.zip'], {'readme.txt'});
            [res, id] = testCase.callAndGetWarning(@() downloadRavenBinaries('highs'));
            testCase.verifyEqual(id, 'RAVEN:downloadRavenBinaries:item');
            testCase.verifyFalse(res.ok);
            testCase.verifySubstring(res.message, 'does not contain');
        end

        function corruptDownloadIsReportedAndOptionallyAnError(testCase)
            % a file that cannot be unpacked is deleted, so that the next call downloads it again
            [d, plat] = testCase.useFolder();
            zipFile = fullfile(d, ['highsmex-1.15.1-' plat '.zip']);
            testCase.writeText(zipFile, 'this is not a zip file');
            res = testCase.callQuiet(@() downloadRavenBinaries('highs'));
            testCase.verifyFalse(res.ok);
            testCase.verifyNotEmpty(res.message);
            testCase.verifyFalse(isfile(zipFile), 'the corrupt file is deleted');
            testCase.writeText(zipFile, 'this is not a zip file');
            testCase.verifyError(@() downloadRavenBinaries('highs', 'errorOnFailure', true), 'RAVEN:downloadRavenBinaries:failed');
        end
    end

    methods (Test)
        % The functions that need an item download it when it is not present

        function modelImportAndExportDownloadLibSBML(testCase)
            d = testCase.useFolder();
            testCase.hideFromPath('raven_sbml.TranslateSBML');
            testCase.assumeEmpty(which('raven_sbml.TranslateSBML'));
            xml = fullfile(findRAVENroot(), 'tutorials', 'data', 'empty.xml');
            evalc('m = importModel(xml);');
            testCase.verifyEqual(m.id, 'empty');
            testCase.verifyTrue(startsWith(which('raven_sbml.TranslateSBML'), d));
            testCase.verifyEqual(testCase.leftovers(d), {'libSBML'}, 'no temporary files stay behind');
            rmpath(fullfile(d, 'libSBML'));
            out = [tempname '.xml'];
            testCase.addTeardown(@() delete(out));
            evalc('exportModel(m, out);');
            testCase.verifyTrue(isfile(out));
        end

        function storedSolverIsDownloaded(testCase)
            d = testCase.useFolder();
            testCase.hideFromPath('highsmex');
            testCase.assumeEmpty(which('highsmex'));
            global RAVENSOLVER %#ok<TLEV>
            before = RAVENSOLVER;
            stored = {};
            if ispref('RAVEN', 'solver'), stored = {getpref('RAVEN', 'solver')}; end
            testCase.addTeardown(@() testCase.restoreSolver(before, stored));
            RAVENSOLVER = '';
            setpref('RAVEN', 'solver', 'highs');
            evalc('solver = getRavenSolver();');
            testCase.verifyEqual(solver, 'highs');
            testCase.verifyTrue(startsWith(which('highsmex'), d));
        end

        function homologySearchUsesTheFolderOfTheDownload(testCase)
            % The files are not always in src/external (read-only installation,
            % preference binaryDir). Scripts replace the executables and write a file.
            testCase.assumeFalse(ispc, 'the replacements are shell scripts');
            d = testCase.useFolder();
            sfx = '';
            if ismac, sfx = '.mac'; end
            tools = {'blast+', 'blastp'; 'blast+', 'makeblastdb'; 'diamond', 'diamond'};
            marker = fullfile(d, 'called');
            for k = 1:size(tools, 1)
                if ~isfolder(fullfile(d, tools{k,1})), mkdir(fullfile(d, tools{k,1})); end
                exe = fullfile(d, tools{k,1}, [tools{k,2} sfx]);
                testCase.writeText(exe, sprintf('#!/bin/sh\necho %s >> "%s"\nexit 1\n', tools{k,2}, marker));
                system(['chmod +x "' exe '"']);
            end
            fa = [tempname '.fasta'];
            testCase.addTeardown(@() delete(fa));
            testCase.writeText(fa, sprintf('>p1\nMKTAYIAKQR\n'));
            try evalc('getBlast(''a'', fa, {''b''}, {fa});'); catch, end
            testCase.verifySubstring(fileread(marker), 'makeblastdb');
            try evalc('getDiamond(''a'', fa, {''b''}, {fa});'); catch, end
            testCase.verifySubstring(fileread(marker), 'diamond');
        end
    end

    methods (Access = private)

        function hideFromPath(testCase, name)
            % Take the folder of a function (or of its package) off the path for one test
            f = which(name);
            if isempty(f), return, end
            folder = fileparts(f);
            if contains(name, '.'), folder = fileparts(folder); end
            rmpath(folder);
            testCase.addTeardown(@() addpath(folder));
        end

        function names = leftovers(~, d)
            % the names in a folder
            names = setdiff({dir(d).name}, {'.', '..'});
        end

        function restoreSolver(~, before, stored)
            global RAVENSOLVER
            RAVENSOLVER = before;
            if isempty(stored)
                rmpref('RAVEN', 'solver');
            else
                setpref('RAVEN', 'solver', stored{1});
            end
        end

        function [d, plat] = useFolder(testCase)
            % A temporary folder that replaces src/external for one test
            d = tempname;
            mkdir(d);
            old = [];
            try old = getpref('RAVEN', 'binaryDir'); catch, end
            setpref('RAVEN', 'binaryDir', d);
            testCase.addTeardown(@() testCase.restoreFolder(old, d));
            switch computer('arch')
                case 'glnxa64', plat = 'linux-x86_64';
                case 'maca64', plat = 'macos-arm64';
                case 'maci64', plat = 'macos-x86_64';
                case 'win64', plat = 'windows-x86_64';
                otherwise, plat = '';
            end
            testCase.assumeNotEmpty(plat, 'no bundles for this platform');
            if strcmp(plat, 'linux-x86_64')
                [~, machine] = system('uname -m');
                testCase.assumeTrue(isempty(regexp(strtrim(machine), '^(aarch64|arm)', 'once')), 'no bundles for Linux on ARM');
            end
        end

        function restoreFolder(~, old, d)
            if isempty(old)
                try rmpref('RAVEN', 'binaryDir'); catch, end
            else
                setpref('RAVEN', 'binaryDir', old);
            end
            clear mex %#ok<CLMEX> Windows cannot delete the file of a loaded MEX function
            subs = dir(d);
            for k = 1:numel(subs)
                if subs(k).isdir && contains([pathsep path pathsep], [pathsep fullfile(d, subs(k).name) pathsep])
                    rmpath(fullfile(d, subs(k).name));
                end
            end
            rmdir(d, 's');
        end

        function [res, id] = callAndGetWarning(~, fcn)
            % call fcn once and return the identifier of the last warning that it raised
            ws = warning('off', 'all');
            cleanup = onCleanup(@() warning(ws)); %#ok<NASGU>
            warning('on', 'RAVEN:downloadRavenBinaries:item');
            lastwarn('');
            res = fcn();
            [~, id] = lastwarn;
        end

        function res = callQuiet(~, fcn)
            % call fcn with the warning of downloadRavenBinaries switched off
            ws = warning('off', 'RAVEN:downloadRavenBinaries:item');
            cleanup = onCleanup(@() warning(ws)); %#ok<NASGU>
            res = fcn();
        end

        function writeText(~, f, text)
            fid = fopen(f, 'w');
            fwrite(fid, text);
            fclose(fid);
        end

        function touch(~, f)
            fid = fopen(f, 'w');
            fwrite(fid, 'x');
            fclose(fid);
        end

        function makeBundle(testCase, d, zipName, members)
            % A ZIP in the folder that holds the given (empty) members
            stage = tempname;
            mkdir(stage);
            for k = 1:numel(members)
                f = fullfile(stage, members{k});
                if ~isfolder(fileparts(f)), mkdir(fileparts(f)); end
                testCase.touch(f);
            end
            zip(fullfile(d, zipName), '*', stage);
            rmdir(stage, 's');
        end
        function p = binPath(~, tool, name)
            if ispc; ext = '.exe'; elseif ismac; ext = '.mac'; else; ext = ''; end
            p = fullfile(findRAVENroot(),'src','external',tool,[name ext]);
        end

        function fetchAndRun(testCase, tool, name, versionArg)
            % Download the tool, then confirm the executable exists and runs.
            downloadRavenBinaries({tool});
            exe = testCase.binPath(tool, name);
            testCase.verifyTrue(isfile(exe), ...
                sprintf('%s not found after download', name));
            [status, ~] = system(['"' exe '" ' versionArg]);
            testCase.verifyEqual(status, 0, ...
                sprintf('%s did not execute (exit status %d)', name, status));
        end
    end
end
