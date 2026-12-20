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

        function toolWithoutBuildForThePlatformIsUnavailable(testCase)
            testCase.assumeTrue(strcmp(computer('arch'), 'maci64'), 'only macOS on Intel has no BLAST+ build');
            res = testCase.callQuiet(@() downloadRavenBinaries('blast+'));
            testCase.verifyFalse(res.ok);
            testCase.verifySubstring(res.message, 'no blast+ build');
        end
    end

    methods (Access = private)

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
            [~, machine] = system('uname -m');
            testCase.assumeTrue(isempty(regexp(strtrim(machine), '^(aarch64|arm)', 'once')), 'no bundles for Linux on ARM');
        end

        function restoreFolder(~, old, d)
            if isempty(old)
                try rmpref('RAVEN', 'binaryDir'); catch, end
            else
                setpref('RAVEN', 'binaryDir', old);
            end
            subs = dir(d);
            for k = 1:numel(subs)
                if subs(k).isdir && ~ismember(subs(k).name, {'.', '..'})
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
