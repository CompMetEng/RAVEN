classdef tIO < RavenTestCase
% tIO  Tests for the import/export and file-utility functions in io/.
%
%   Format support is exercised mainly via export->import round-trips on the
%   test model and via importing the tutorial 'empty' files.

    methods (Test)

        function exportForGitWritesDependencies(testCase)
            % Exercises the toolbox-version lookup in exportForGit via the
            % dependencies.txt it writes
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            evalc('model = importModel(f);');
            outDir = tempname; mkdir(outDir);
            c = onCleanup(@() rmdir(outDir,'s'));
            evalc("exportForGit(model,'path',outDir,'formats',{'xml'},'subDirs',false)");
            dep = fileread(fullfile(outDir,'dependencies.txt'));
            testCase.verifySubstring(dep, 'RAVEN_toolbox');
        end

        function exportForGitKeepsPositionOfMainBranchFlag(testCase)
            % The fifth positional argument is mainBranchFlag and the sixth
            % is subDirs, as in calls written for earlier versions: with
            % only the flag given, subDirs keeps its default and the files
            % are written in subfolders.
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            evalc('model = importModel(f);');
            outDir = tempname; mkdir(outDir);
            c = onCleanup(@() rmdir(outDir,'s'));
            evalc("exportForGit(model,'pre',outDir,{'xml'},false)");
            testCase.verifyTrue(isfile(fullfile(outDir,'model','xml','pre.xml')));
            testCase.verifyFalse(isfile(fullfile(outDir,'pre.xml')));

            % The call used for Human-GEM: empty subDirs slot, flag false
            flatDir = tempname; mkdir(flatDir);
            c2 = onCleanup(@() rmdir(flatDir,'s'));
            evalc("exportForGit(model,'Human-GEM',flatDir,{'xml','txt'},'',false)");
            testCase.verifyTrue(isfile(fullfile(flatDir,'Human-GEM.xml')));
            testCase.verifyTrue(isfile(fullfile(flatDir,'Human-GEM.txt')));
            testCase.verifyFalse(isfolder(fullfile(flatDir,'model')));
        end

        function exportForGitRefusesFlagsThatAreNotLogical(testCase)
            % Text and other types raise before anything is written; a
            % numeric 0 or 1 is accepted as a flag.
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            evalc('model = importModel(f);');
            outDir = tempname; mkdir(outDir);
            c = onCleanup(@() rmdir(outDir,'s'));
            for flag = {'mainBranchFlag','subDirs','COBRAtext','neverPrefixIDs'}
                for bad = {'false', "true", {1}, 2, [1 0], NaN, complex(1,0)}
                    testCase.verifyError(@() exportForGit(model,'path',outDir,'formats',{'xml'},flag{1},bad{1}), 'RAVEN:badInput');
                end
            end
            d = dir(outDir);
            testCase.verifyEmpty(setdiff({d.name},{'.','..'}));
            evalc("exportForGit(model,'path',outDir,'formats',{'xml'},'mainBranchFlag',0,'subDirs',0,'COBRAtext',0,'neverPrefixIDs',0)");
            testCase.verifyTrue(isfile(fullfile(outDir,'model.xml')));
        end

        function exportForGitMainBranchFlagRefusesOtherBranch(testCase)
            % Skipped when the checkout under test is on main or master.
            [~,branch] = system(['git -C "' testCase.ravenRoot '" rev-parse --abbrev-ref HEAD']);
            testCase.assumeFalse(any(strcmp(strtrim(branch),{'main','master'})), 'checkout is on the main branch');
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            evalc('model = importModel(f);');
            outDir = tempname; mkdir(outDir);
            c = onCleanup(@() rmdir(outDir,'s'));
            testCase.verifyError(@() exportForGit(model,'path',outDir,'formats',{'xml'},'mainBranchFlag',true,'subDirs',false), 'RAVEN:notMainBranch');
        end

        function exportForGitCreatesMissingPath(testCase)
            % A path that does not exist, with missing parent folders, is
            % created with and without the per-format subfolders.
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            evalc('model = importModel(f);');
            root = tempname; mkdir(root);
            c = onCleanup(@() rmdir(root,'s'));
            flatDir = fullfile(root,'a','b','flat');
            evalc("exportForGit(model,'path',flatDir,'formats',{'xml'},'subDirs',false)");
            testCase.verifyTrue(isfile(fullfile(flatDir,'model.xml')));
            testCase.verifyTrue(isfile(fullfile(flatDir,'dependencies.txt')));
            treeDir = fullfile(root,'c','d','tree');
            evalc("exportForGit(model,'path',treeDir,'formats',{'xml'},'subDirs',true)");
            testCase.verifyTrue(isfile(fullfile(treeDir,'model','xml','model.xml')));
        end

        function exportForGitTxtKeepsBoundsExactly(testCase)
            % The txt file is a lossless table: bounds and objective are
            % written with the digits needed to read them back unchanged.
            m = testCase.taskTestModel();
            m.lb(2) = -1/3; m.ub(2) = 0.1; m.ub(3) = 1e-7;
            outDir = tempname; mkdir(outDir);
            c = onCleanup(@() rmdir(outDir,'s'));
            evalc("exportForGit(m,'path',outDir,'formats',{'txt'},'subDirs',false)");
            lines = strsplit(strtrim(fileread(fullfile(outDir,'model.txt'))), newline);
            testCase.verifyEqual(strsplit(lines{1}, sprintf('\t'), 'CollapseDelimiters', false), ...
                {'Rxn id','Formula','Gene-reaction association','LB','UB','Objective'});
            fields = cellfun(@(l) strsplit(l, sprintf('\t'), 'CollapseDelimiters', false), lines(2:end), 'UniformOutput', false);
            ids = cellfun(@(f) f{1}, fields, 'UniformOutput', false);
            [~, order] = ismember(ids, m.rxns);
            lb = cellfun(@(f) str2double(f{4}), fields);
            ub = cellfun(@(f) str2double(f{5}), fields);
            testCase.verifyEqual(lb(:), m.lb(order));
            testCase.verifyEqual(ub(:), m.ub(order));
            testCase.verifyTrue(any(strcmp(cellfun(@(f) f{4}, fields, 'UniformOutput', false), '0.3333333333333333')) ...
                || any(strcmp(cellfun(@(f) f{4}, fields, 'UniformOutput', false), '-0.3333333333333333')));
            testCase.verifyFalse(any(cellfun(@(f) endsWith(f{2}, ' '), fields)));
        end

        function importModelHandlesSpeciesAndReactionEdgeCases(testCase)
            % A model where: some species have no SBO term while others do
            % (and disagree with each other); a multi-reaction objective;
            % a reaction with more than one SUBSYSTEM note; and species
            % whose charge is genuinely (not just by default) zero.
            f = fullfile(testCase.ravenRoot,'tests','function_tests','test_data', ...
                'importModelEdgeCases.xml');
            evalc('m = importModel(f);');

            % SBO terms must land on the metabolite that actually has them,
            % not be shifted onto the wrong one because one species (m2)
            % has none.
            testCase.verifyTrue(isfield(m,'metMiriams'));
            testCase.verifyEmpty(m.metMiriams{strcmp(m.mets,'m2')});
            testCase.verifyNotEmpty(m.metMiriams{strcmp(m.mets,'m3')});

            % Both reactions in the combined objective must be captured.
            testCase.verifyEqual(m.c(strcmp(m.rxns,'r1')), 1);
            testCase.verifyEqual(m.c(strcmp(m.rxns,'r2')), 2);

            % Two SUBSYSTEM notes on one reaction must stay two entries.
            testCase.verifyEqual(numel(m.subSystems{strcmp(m.rxns,'r1')}), 2);

            % All-genuinely-neutral charges must not be dropped.
            testCase.verifyTrue(isfield(m,'metCharges'));
            testCase.verifyEqual(m.metCharges, zeros(4,1));
        end

        function importModelStripsRegexSpecialCompartmentName(testCase)
            % A compartment name containing regex metacharacters ("Golgi
            % (cis)") must still be recognized and stripped from the
            % metabolite name suffix, not corrupt the matching pattern.
            f = fullfile(testCase.ravenRoot,'tests','function_tests','test_data', ...
                'importModelSpecialCompName.xml');
            evalc('m = importModel(f);');
            testCase.verifyEqual(m.metNames{1}, 'metabolite one');
        end

        function importModelReadsSBML(testCase)
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            evalc('m = importModel(f);');
            testCase.verifyTrue(isfield(m, 'rxns'));
        end

        function readYAMLmodelReadsYml(testCase)
            f = fullfile(testCase.ravenRoot,'tutorials','data','empty.yml');
            evalc('m = readYAMLmodel(f);');
            testCase.verifyTrue(isfield(m, 'rxns'));
        end

        function parseYAMLReturnsNestedTree(testCase)
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            fid = fopen(f,'w');
            fprintf(fid, [ ...
                '# a full-line comment\n' ...
                'prelude:\n' ...
                '  reset_exchanges: out  # trailing comment\n' ...
                'cofactor_pseudoreaction:\n' ...
                '  rxn_id: r_4598\n' ...
                '  remove_mets:\n' ...
                '    - { met: s_3714 }\n' ...
                'bounds:\n' ...
                '  - { rxn: r_1654, lb: -1000 }\n' ...
                '  - { rxn: r_1663, lb: 0, ub: 0 }\n' ...
                'expected_uptake_count: 15\n']);
            fclose(fid);

            out = parseYAML(f);
            testCase.verifyEqual(out.prelude.reset_exchanges, 'out')
            testCase.verifyEqual(out.cofactor_pseudoreaction.rxn_id, 'r_4598')
            testCase.verifyEqual(out.cofactor_pseudoreaction.remove_mets{1}.met, 's_3714')
            testCase.verifyEqual(numel(out.bounds), 2)
            testCase.verifyEqual(out.bounds{1}.rxn, 'r_1654')
            testCase.verifyEqual(out.bounds{1}.lb, -1000)
            testCase.verifyFalse(isfield(out.bounds{1}, 'ub'))
            testCase.verifyEqual(out.bounds{2}.ub, 0)
            testCase.verifyEqual(out.expected_uptake_count, 15)
        end

        function readYAMLmodelKeepsTrailingUnusedMetabolite(testCase)
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            mta.metNames = {'unusedMet'};
            mta.compartments = {'c'};
            evalc('m = addMets(testCase.model, mta);');
            evalc('writeYAMLmodel(m, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(size(m2.S), [numel(m2.mets) numel(m2.rxns)]);
            testCase.verifyEqual(numel(m2.mets), numel(m.mets));
        end

        function parseYAMLReadsSequenceOfMappings(testCase)
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            fid = fopen(f,'w');
            fprintf(fid, [ ...
                'chains:\n' ...
                '  - label: "16:0"\n' ...
                '    acyl: [a b, c]\n' ...
                '    members:\n' ...
                '      - x (1)\n' ...
                '      - 16:0\n' ...
                '  - label: "18:1"\n' ...
                '    acyl: []\n' ...
                'after: 1\n']);
            fclose(fid);

            out = parseYAML(f);
            testCase.verifyEqual(numel(out.chains), 2)
            testCase.verifyEqual(out.chains{1}.label, '16:0')
            testCase.verifyEqual(out.chains{1}.acyl, {'a b'; 'c'})
            testCase.verifyEqual(out.chains{1}.members, {'x (1)'; '16:0'})
            testCase.verifyEqual(out.chains{2}.label, '18:1')
            testCase.verifyEqual(out.after, 1)
        end

        function exportImportSBMLRoundTrip(testCase)
            f = [tempname '.xml'];
            testCase.addTeardown(@() delete(f));
            evalc('exportModel(testCase.model, f);');
            evalc('m2 = importModel(f);');
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function exportImportSBMLRoundTripPreservesDeltaG(testCase)
            % rxnDeltaG/metDeltaG round-trip through a <p>deltaG: VALUE</p>
            % notes entry -- the same key and format raven-toolbox reads
            % and writes, so either toolbox's SBML file is a complete
            % round trip for the other (RAVEN#724). An untouched reaction
            % or metabolite stays NaN, and the field is omitted entirely
            % if nothing in the model has a value. Values are the kind of
            % magnitude a real thermodynamic estimate has, not contrived
            % high-precision ones: num2str's default precision (no digits
            % argument) is exact for these, same as Confidence Level.
            m = testCase.model;
            m.rxnDeltaG = NaN(numel(m.rxns), 1);
            m.rxnDeltaG(1) = -8.7;
            m.metDeltaG = NaN(numel(m.mets), 1);
            m.metDeltaG(1) = 7.5;

            f = [tempname '.xml'];
            testCase.addTeardown(@() delete(f));
            evalc('exportModel(m, f);');
            evalc('m2 = importModel(f);');

            testCase.verifyEqual(m2.rxnDeltaG(1), -8.7, 'AbsTol', 1e-9);
            testCase.verifyTrue(isnan(m2.rxnDeltaG(2)));
            testCase.verifyEqual(m2.metDeltaG(1), 7.5, 'AbsTol', 1e-9);
            testCase.verifyTrue(isnan(m2.metDeltaG(2)));
        end

        function exportModelOmitsDeltaGFieldWhenAllNaN(testCase)
            f = [tempname '.xml'];
            testCase.addTeardown(@() delete(f));
            evalc('exportModel(testCase.model, f);');
            evalc('m2 = importModel(f);');
            testCase.verifyFalse(isfield(m2, 'rxnDeltaG'));
            testCase.verifyFalse(isfield(m2, 'metDeltaG'));
        end

        function exportModelWithUnequalSubsystemCounts(testCase)
            % Reactions with different numbers of subsystems (row cells)
            % must export to SBML and keep their subsystems.
            m = testCase.model;
            m.subSystems = repmat({{'S1'}}, numel(m.rxns), 1);
            m.subSystems{1} = {'S1','S2'};
            f = [tempname '.xml'];
            testCase.addTeardown(@() delete(f));
            evalc('exportModel(m, f);');
            evalc('m2 = importModel(f);');
            testCase.verifyEqual(sort(m2.subSystems{1}(:)), {'S1';'S2'});
            testCase.verifyEqual(m2.subSystems{2}(:), {'S1'});
        end

        function exportToExcelFormatWritesFile(testCase)
            f = [tempname '.xlsx'];
            testCase.addTeardown(@() delete(f));
            evalc('exportToExcelFormat(testCase.model, f);');
            testCase.verifyTrue(exist(f,'file')==2);
        end

        function exportToExcelFormatWritesEcSheets(testCase)
            % Enzyme-constrained (GECKO) models get two extra export-only
            % sheets, ENZYMES and ENZRXNS, holding the model.ec contents.
            model = testCase.model;
            model.ec.geckoLight = false;
            model.ec.rxns     = model.rxns(1:2);
            model.ec.kcat     = [13.7; 0];
            model.ec.source   = {'brenda'; ''};
            model.ec.notes    = {'note1'; ''};
            model.ec.eccodes  = {'1.1.1.1'; '2.7.1.1;2.7.1.2'};
            model.ec.genes    = model.genes(1:2);
            model.ec.enzymes  = {'P0A1'; 'P0A2'};
            model.ec.mw       = [51000; NaN];
            model.ec.sequence = {'MABC'; 'MDEF'};
            model.ec.concs    = [NaN; 0.5];
            model.ec.rxnEnzMat = [1 2; 0 1];   % R1: P0A1 x1, P0A2 x2; R2: P0A2 x1

            f = [tempname '.xlsx'];
            testCase.addTeardown(@() delete(f));
            evalc('exportToExcelFormat(model, f);');

            sheets = sheetnames(f);
            testCase.verifyTrue(any(strcmp(sheets,'ENZYMES')));
            testCase.verifyTrue(any(strcmp(sheets,'ENZRXNS')));

            % NaN mw/conc are written as blanks; the kcat 0 sentinel is kept.
            enz = readcell(f,'Sheet','ENZYMES');
            testCase.verifyEqual(string(enz(1,2:6)),["ID","GENE","MW","SEQUENCE","CONC"]);
            testCase.verifyEqual(string(enz{2,2}),"P0A1");
            testCase.verifyEqual(enz{2,4},51000,'AbsTol',1e-9);

            ecrxn = readcell(f,'Sheet','ENZRXNS');
            testCase.verifyEqual(string(ecrxn(1,2:7)),["ID","KCAT","SOURCE","NOTE","EC-NUMBER","ENZYMES"]);
            testCase.verifyEqual(ecrxn{2,3},13.7,'AbsTol',1e-9);
            testCase.verifyEqual(string(ecrxn{3,6}),"2.7.1.1;2.7.1.2");
            % ENZYMES column: 'enzyme:count' subunit stoichiometry from rxnEnzMat
            testCase.verifyEqual(string(ecrxn{2,7}),"P0A1:1;P0A2:2");
            testCase.verifyEqual(string(ecrxn{3,7}),"P0A2:1");
        end

        function writeReadYAMLRoundTrip(testCase)
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(testCase.model, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function writeYAMLmodelOmitsEnzymesOfEcReactionWithoutEnzymes(testCase)
            % An ec reaction whose rxnEnzMat row is empty has no enzymes
            % entry in the file; the reaction before and after keep theirs.
            m = testCase.ecYamlModel();
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            txt = fileread(f);
            % two ec reactions with enzymes and two ec-enzymes entries
            testCase.verifyEqual(numel(strfind(txt, '- enzymes:')), 4);
            lines = splitlines(txt);
            idx = find(strcmp(strtrim(lines), '- id: ec_R2'));
            testCase.verifyEqual(numel(idx), 1);
            testCase.verifyFalse(contains(lines{idx+1}, 'enzymes'));
            testCase.verifyFalse(contains(lines{idx+2}, 'enzymes'));
        end

        function readYAMLmodelReadsEcReactionWithoutEnzymes(testCase)
            % The reaction without enzymes has a zero row in rxnEnzMat and
            % keeps its id and kcat; the other rows are unchanged.
            m = testCase.ecYamlModel();
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.ec.rxns, m.ec.rxns);
            testCase.verifyEqual(m2.ec.kcat, m.ec.kcat, 'AbsTol', 1e-9);
            testCase.verifyEqual(full(m2.ec.rxnEnzMat), m.ec.rxnEnzMat);
        end

        function readYAMLmodelReadsOlderEmptyEnzymesForms(testCase)
            % Files written earlier carry a content-less "enzymes: !!omap"
            % or "enzymes: !!omap []" for a reaction without enzymes.
            m = testCase.ecYamlModel();
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            txt = fileread(f);
            forms = {'    - enzymes: !!omap', '    - enzymes: !!omap []'};
            for i = 1:numel(forms)
                lines = splitlines(txt);
                idx = find(strcmp(strtrim(lines), '- id: ec_R2'));
                lines = [lines(1:idx+1); forms(i); lines(idx+2:end)];
                g = [tempname '.yml'];
                testCase.addTeardown(@() delete(g));
                fid = fopen(g, 'w');
                fprintf(fid, '%s', strjoin(lines, newline));
                fclose(fid);
                evalc('m2 = readYAMLmodel(g);');
                testCase.verifyEqual(m2.ec.rxns, m.ec.rxns);
                testCase.verifyEqual(full(m2.ec.rxnEnzMat), m.ec.rxnEnzMat);
            end
        end

        function readYAMLmodelKeepsSubsystemsAligned(testCase)
            % Reactions without a subsystem sit between, before and after
            % those with one: each subsystem stays with its own reaction,
            % and the result is a column of chars that checkModelStruct
            % accepts.
            m = testCase.model;
            n = numel(m.rxns);
            m.subSystems = repmat({{''}}, n, 1);
            withSubsystem = [2 5 n-3];
            names = {'Alpha'; 'Beta'; 'Gamma'};
            for i = 1:numel(withSubsystem)
                m.subSystems{withSubsystem(i)} = names(i);
            end
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyTrue(iscolumn(m2.subSystems));
            testCase.verifyEqual(numel(m2.subSystems), n);
            testCase.verifyTrue(iscellstr(m2.subSystems));
            expected = repmat({''}, n, 1);
            expected(withSubsystem) = names;
            testCase.verifyEqual(string(m2.subSystems), string(expected));
            ws = warning('off', 'RAVEN:modelError');
            testCase.addTeardown(@() warning(ws));
            try
                evalc('checkModelStruct(m2, ''throwErrors'', true);');
            catch err
                testCase.verifyFail(['checkModelStruct refused the model: ' err.message]);
            end
        end

        function readYAMLmodelKeepsNestedSubsystemsAligned(testCase)
            % Reactions with several subsystems sit next to reactions with
            % one and with none: every entry is a cell of chars, each stays
            % with its own reaction, and checkModelStruct accepts the model.
            m = testCase.model;
            n = numel(m.rxns);
            m.subSystems = repmat({{''}}, n, 1);
            nested = {3, {'Alpha'; 'Delta'}; ...
                      6, {'Beta'}; ...
                      n-2, {'Gamma'; 'Epsilon'; 'Zeta'}};
            for i = 1:size(nested,1)
                m.subSystems{nested{i,1}} = nested{i,2};
            end
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyTrue(iscolumn(m2.subSystems));
            testCase.verifyEqual(numel(m2.subSystems), n);
            testCase.verifyTrue(all(cellfun(@iscell, m2.subSystems)));
            for i = 1:n
                row = find([nested{:,1}] == i);
                if isempty(row)
                    testCase.verifyTrue(isempty([m2.subSystems{i}{:}]), ...
                        sprintf('reaction %d has no subsystem', i));
                else
                    testCase.verifyEqual(string(m2.subSystems{i}), ...
                        string(nested{row,2}), sprintf('reaction %d', i));
                end
            end
            ws = warning('off', 'RAVEN:modelError');
            testCase.addTeardown(@() warning(ws));
            try
                evalc('checkModelStruct(m2, ''throwErrors'', true);');
            catch err
                testCase.verifyFail(['checkModelStruct refused the model: ' err.message]);
            end
        end

        function writeYAMLmodelQuotesYAML11Booleans(testCase)
            % A YAML 1.1 loader such as PyYAML reads a plain y, n, yes, no,
            % on or off in any case as a boolean, so these values are
            % double-quoted. Longer words that start with them stay plain.
            m = testCase.model;
            quoted = {'NO'; 'Y'; 'n'; 'on'; 'yes'; 'off'};
            plain  = {'NOS1'; 'onion'; 'off-target'};
            m.metNames(1:6)    = quoted;
            m.metFormulas(1:6) = quoted;
            m.metNames(7:9)    = plain;
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            lines = splitlines(fileread(f));
            for i = 1:numel(quoted)
                testCase.verifyTrue(any(strcmp(lines, ['    - name: "' quoted{i} '"'])), quoted{i});
                testCase.verifyTrue(any(strcmp(lines, ['    - formula: "' quoted{i} '"'])), quoted{i});
            end
            for i = 1:numel(plain)
                testCase.verifyTrue(any(strcmp(lines, ['    - name: ' plain{i}])), plain{i});
            end
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.metNames(1:9), m.metNames(1:9));
            testCase.verifyEqual(m2.metFormulas(1:6), quoted);
        end

        function writeYAMLmodelWritesShortestRoundTripFloats(testCase)
            % Non-integers are written with as many digits as needed to read
            % back exactly (as Python does), not cut at 15 digits.
            m = testCase.model;
            m.lb(1) = 0.1 + 0.2;
            m.ub(1) = 1/3;
            m.lb(2) = 1.5e-7;
            m.ub(2) = 2.5;
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            txt = fileread(f);
            testCase.verifySubstring(txt, 'upper_bound: 0.3333333333333333');
            testCase.verifySubstring(txt, 'lower_bound: 0.30000000000000004');
            testCase.verifySubstring(txt, 'lower_bound: 1.5e-07');
            testCase.verifySubstring(txt, 'upper_bound: 2.5');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.lb(1), m.lb(1));
            testCase.verifyEqual(m2.ub(1), m.ub(1));
            testCase.verifyEqual(m2.lb(2), m.lb(2));
        end

        function readYAMLmodelJoinsContinuationStartingWithDash(testCase)
            % A writer that wraps long scalars can break a name right
            % before a dash, so the continuation line starts with "-"
            % without being a list item (as in the KEGG reference model).
            m = testCase.model;
            m.rxnNames{1} = 'PLACEHOLDER';
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            txt = fileread(f);
            txt = strrep(txt, 'name: PLACEHOLDER', sprintf(['name: naphthalene,NADPH:oxygen ' ...
                'oxidoreductase (RH-hydroxylating or \n        -epoxidizing)']));
            fid = fopen(f, 'w'); fwrite(fid, txt); fclose(fid);
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.rxnNames{1}, ...
                'naphthalene,NADPH:oxygen oxidoreductase (RH-hydroxylating or -epoxidizing)');
            testCase.verifyEqual(numel(m2.rxns), numel(m.rxns));
        end

        function writeReadYAMLNestsEcRxnEnzymes(testCase)
            % Each ec-rxns entry lists its enzymes as a mapping under the
            % "enzymes" key, so the enzyme lines are indented deeper than
            % that key; at the same depth a YAML parser reads them as
            % siblings of "enzymes" and the mapping as empty.
            model = testCase.model;
            model.ec.geckoLight = false;
            model.ec.rxns     = model.rxns(1:2);
            model.ec.kcat     = [13.7; 2];
            model.ec.source   = {'brenda'; 'dlkcat'};
            model.ec.notes    = {''; ''};
            model.ec.eccodes  = {'1.1.1.1'; '2.7.1.1;2.7.1.2'};
            model.ec.genes    = model.genes(1:2);
            model.ec.enzymes  = {'P0A1'; 'P0A2'};
            model.ec.mw       = [51000; 42000];
            model.ec.sequence = {'MABC'; 'MDEF'};
            model.ec.concs    = [NaN; NaN];
            model.ec.rxnEnzMat = [1 2; 0 1];

            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(model, f);');

            lines = splitlines(fileread(f));
            enzKey = find(strcmp(lines, '    - enzymes: !!omap'));
            testCase.verifyNumElements(enzKey, 2);
            testCase.verifyEqual(lines(enzKey(1)+(1:2)), ...
                {'      - P0A1: 1.0'; '      - P0A2: 2.0'});
            testCase.verifyEqual(lines(enzKey(2)+1), {'      - P0A2: 1.0'});

            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.ec.enzymes, model.ec.enzymes);
            testCase.verifyEqual(m2.ec.rxnEnzMat, model.ec.rxnEnzMat);
        end

        function writeReadYAMLPreservesCompartmentAnnotations(testCase)
            % Compartment annotations must round-trip, and must not be read
            % back as additional compartments.
            m = testCase.model;
            m.compMiriams = cell(numel(m.comps),1);
            m.compMiriams{1}.name  = {'go'};
            m.compMiriams{1}.value = {'GO:0005737'};
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.comps, m.comps);
            testCase.verifyEqual(m2.compNames, m.compNames);
            testCase.verifyEqual(m2.compMiriams{1}.name, {'go'});
            testCase.verifyEqual(m2.compMiriams{1}.value, {'GO:0005737'});
        end

        function writeReadYAMLPreservesUnknownAnnotationFields(testCase)
            % A caller-specific metaData field with no RAVEN-defined slot
            % (e.g. a `geckopy_version` field) must survive a write/read
            % round trip instead of being silently dropped, same as the
            % fixed annoFields set (taxonomy here).
            m = testCase.model;
            m.annotation.taxonomy = 'taxonomy/4932';
            m.annotation.geckopyVersion = '0.2.1';
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.annotation.taxonomy, 'taxonomy/4932');
            testCase.verifyEqual(m2.annotation.geckopyVersion, '0.2.1');
        end

        function readYAMLmodelReadsNotesMaps(testCase)
            % cobrapy and raven-toolbox write other tools' notes as a map
            % under "notes"; its entries are read into the note text.
            m = testCase.model;
            m.metNotes = repmat({''}, numel(m.mets), 1);
            m.rxnNotes = repmat({''}, numel(m.rxns), 1);
            m.metNotes{1} = 'METPLACEHOLDER';
            m.rxnNotes{1} = 'RXNPLACEHOLDER';
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(m, f);');
            txt = fileread(f);
            % The metabolite's map has a key named like an entry field and a
            % quoted list item with ': ', and is followed by an annotation.
            txt = regexprep(txt, '( *)- notes: METPLACEHOLDER', ...
                ['$1- notes: !!omap\n$1  - enzyme_usage: Enzyme-usage pseudometabolite\n' ...
                 '$1  - name: other\n$1  - refs:\n$1    - "PMID: 1"\n$1    - b\n' ...
                 '$1- annotation: !!omap\n$1  - sbo: SBO:0000252']);
            % The reaction's map comes before other fields, has keys named
            % like entry fields and a list value.
            txt = regexprep(txt, '( *)- notes: RXNPLACEHOLDER', ...
                ['$1- notes: !!omap\n$1  - geckopy_warning: no match for g1\n$1  - id: R99\n' ...
                 '$1  - name: other\n$1  - refs:\n$1    - a\n$1    - b\n$1  - note: curated\n' ...
                 '$1- rxnFrom: test']);
            fid = fopen(f, 'w'); fwrite(fid, txt); fclose(fid);
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.metNotes{1}, ...
                'enzyme_usage: Enzyme-usage pseudometabolite; name: other; refs: PMID: 1, b');
            testCase.verifyEqual(m2.metNames, m.metNames);
            testCase.verifyTrue(any(strcmp(m2.metMiriams{1}.name, 'sbo')));
            testCase.verifyEqual(m2.rxnNotes{1}, ...
                'geckopy_warning: no match for g1; id: R99; name: other; refs: a, b; curated');
            testCase.verifyEqual(m2.rxns, m.rxns);
            testCase.verifyEqual(m2.rxnNames, m.rxnNames);
            testCase.verifyEqual(m2.rxnFrom{1}, 'test');
            testCase.verifyEqual(numel(m2.mets), numel(m.mets));
            testCase.verifyEqual(numel(m2.rxns), numel(m.rxns));
        end

        function exportForGitWritesRepo(testCase)
            d = [tempname filesep];
            mkdir(d);
            testCase.addTeardown(@() rmdir(d, 's'));
            evalc('exportForGit(testCase.model, ''ec'', d, {''yml''});');
            testCase.verifyNotEmpty(dir(fullfile(d,'**','*.yml')));
        end

        function checkFileExistenceFindsFile(testCase)
            f = fullfile(testCase.ravenRoot,'tests','function_tests', ...
                'test_data','ecoli_textbook.mat');
            out = checkFileExistence(f, 1, false, true);
            testCase.verifyNotEmpty(out);
        end

        function checkFileExistenceAcceptsForwardSlashes(testCase)
            % An absolute Windows path may be written with forward slashes:
            % MATLAB accepts them everywhere, and anything handing RAVEN a path
            % built by another tool is likely to use them. Treating such a path
            % as relative appends the working directory and turns
            % "C:/data/model.mat" into "C:\somewhere\C:\data\model.mat".
            f = fullfile(testCase.ravenRoot,'tests','function_tests', ...
                'test_data','ecoli_textbook.mat');
            out = checkFileExistence(strrep(f,'\','/'), 1, false, true);
            testCase.verifyNotEmpty(out);
        end

        function cleanSheetTrimsComments(testCase)
            raw = {'#comment', '#comment'; 'a', 'b'; '', ''};
            out = cleanSheet(raw);
            testCase.verifyClass(out, 'cell');
        end

        function writeExcelRoundTrips(testCase)
            % writeExcel generates the .xlsx (Office Open XML) directly, with
            % no external library; read it back with base MATLAB to confirm
            % the sheets, values and types survive.
            f = [tempname '.xlsx'];
            testCase.addTeardown(@() delete(f));
            s(1).name='RXNS'; s(1).header={'ID','VALUE'};
            s(1).data={'r1',1.5; 'r2',-3};
            s(2).name='METS'; s(2).header={'ID'}; s(2).data={'m1'};
            writeExcel(f, s);
            testCase.verifyEqual(sort(string(sheetnames(f))),["METS";"RXNS"]);
            raw = readcell(f,'Sheet','RXNS');
            testCase.verifyEqual(string(raw(1,:)),["ID","VALUE"]);
            testCase.verifyEqual(string(raw{2,1}),"r1");
            testCase.verifyEqual(raw{2,2},1.5,'AbsTol',1e-9);
        end

    end

    methods (Access = private)
        function m = ecYamlModel(testCase)
            % Model with three ec reactions; the second has no enzymes.
            m = testCase.model;
            m.ec.geckoLight = false;
            m.ec.rxns     = {'ec_R1'; 'ec_R2'; 'ec_R3'};
            m.ec.kcat     = [13.7; 5; 2];
            m.ec.source   = {'brenda'; 'standard'; ''};
            m.ec.notes    = {''; ''; ''};
            m.ec.eccodes  = {'1.1.1.1'; ''; ''};
            m.ec.genes    = m.genes(1:2);
            m.ec.enzymes  = {'P0A1'; 'P0A2'};
            m.ec.mw       = [51000; 40000];
            m.ec.sequence = {'MABC'; 'MDEF'};
            m.ec.concs    = [NaN; NaN];
            m.ec.rxnEnzMat = [1 2; 0 0; 0 1];
        end
    end
end
