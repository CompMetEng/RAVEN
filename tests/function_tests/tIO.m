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


        function exportModelKeepsSeveralObjectiveReactions(testCase)
            % All reactions stay in the file, and the objective has one term per
            % reaction with a coefficient.
            m = ioSmallModel();
            m.c = [0; 0; 1; 2];
            m2 = ioRoundTrip(m, 'xml');
            testCase.verifyEqual(m2.rxns, m.rxns);
            testCase.verifyEqual(full(m2.c), m.c);
            testCase.verifyEqual(full(m2.S), full(m.S));
        end

        function yamlRoundTripKeepsInfiniteBounds(testCase)
            m = ioSmallModel();
            m.ub(2) = Inf; m.lb(3) = -Inf; m.rev(3) = 1;
            m2 = ioRoundTrip(m, 'yml');
            testCase.verifyEqual(m2.lb, m.lb);
            testCase.verifyEqual(m2.ub, m.ub);
        end

        function parseYAMLReadsSequenceAtIndentOfItsKey(testCase)
            % The list items may have the same indent as the key, and the keys after
            % the list are still read.
            f = writeTempText(sprintf('media:\n- glucose\n- oxygen\nouter:\n  inner:\n  - 1\ngrowth: 0.4\n'), '.yml');
            testCase.addTeardown(@() delete(f));
            out = parseYAML(f);
            testCase.verifyEqual(out.media, {'glucose'; 'oxygen'});
            testCase.verifyEqual(out.outer.inner, {1});
            testCase.verifyEqual(out.growth, 0.4);
        end

        function parseYAMLRefusesLinesItCannotPlace(testCase)
            % Text that continues on a second line is not supported: it must not
            % end the document without a message.
            f = writeTempText(sprintf('text: first\n  second\nafter: 1\n'), '.yml');
            testCase.addTeardown(@() delete(f));
            testCase.verifyError(@() parseYAML(f), 'parseYAML:invalidLine');
        end

        function parseYAMLReadsHashApostropheAndEscapes(testCase)
            lines = {'source: https://example.org/page#table2', ...
                'pool: 5''-AMP pool # measured', ...
                '3''-AMP: 10', ...
                'single: ''it''''s # text'' # comment', ...
                'double: "a \"b\" # c"', ...
                'flow: {name: 5''-AMP, lb: -.inf}', ...
                'ratio: a:b'};
            f = writeTempText(strjoin(lines, newline), '.yml');
            testCase.addTeardown(@() delete(f));
            out = parseYAML(f);
            testCase.verifyEqual(out.source, 'https://example.org/page#table2');
            testCase.verifyEqual(out.pool, '5''-AMP pool');
            testCase.verifyEqual(out.f_3_AMP, 10);
            testCase.verifyEqual(out.single, 'it''s # text');
            testCase.verifyEqual(out.double, 'a "b" # c');
            testCase.verifyEqual(out.flow.name, '5''-AMP');
            testCase.verifyEqual(out.flow.lb, -Inf);
            testCase.verifyEqual(out.ratio, 'a:b');
        end

        function exportForGitCOBRAtextUsesMetaboliteIds(testCase)
            m = ioSmallModel();
            d = tempname; mkdir(d);
            c = onCleanup(@() rmdir(d, 's'));
            evalc("exportForGit(m,'path',d,'formats',{'txt'},'subDirs',false,'COBRAtext',true)");
            lines = strsplit(fileread(fullfile(d, 'model.txt')), newline);
            fields = strsplit(lines{startsWith(lines, ['R1' char(9)])}, char(9), 'CollapseDelimiters', false);
            testCase.verifyEqual(regexprep(strtrim(fields{2}), '\s+', ' '), 'a_c -> b_c');
        end

        function exportForGitWritesTxtOfModelWithoutGenes(testCase)
            m = rmfield(ioSmallModel(), {'genes','grRules','rxnGeneMat'});
            d = tempname; mkdir(d);
            c = onCleanup(@() rmdir(d, 's'));
            evalc("exportForGit(m,'path',d,'formats',{'txt'},'subDirs',false)");
            lines = strsplit(strtrim(fileread(fullfile(d, 'model.txt'))), newline);
            testCase.verifyNumElements(lines, 5);
        end

        function exportForGitTakesTheVersionFromTheToolboxFolder(testCase)
            % The folder above GECKO has its own version.txt, which must not be used.
            d = tempname; mkdir(fullfile(d, 'GECKO'));
            c = onCleanup(@() rmdir(d, 's'));
            fclose(fopen(fullfile(d, 'GECKO', 'GECKOInstaller.m'), 'w'));
            fid = fopen(fullfile(d, 'version.txt'), 'w'); fprintf(fid, '9.9.9'); fclose(fid);
            oldPath = addpath(fullfile(d, 'GECKO'));
            c2 = onCleanup(@() path(oldPath));
            m = ioSmallModel();
            m.ec = struct();
            evalc("exportForGit(m,'path',d,'formats',{'txt'},'subDirs',false)");
            testCase.verifySubstring(fileread(fullfile(d, 'dependencies.txt')), sprintf('GECKO_toolbox\tdevelop'));
            fid = fopen(fullfile(d, 'GECKO', 'version.txt'), 'w'); fprintf(fid, '1.2.3\n'); fclose(fid);
            evalc("exportForGit(m,'path',d,'formats',{'txt'},'subDirs',false)");
            testCase.verifySubstring(fileread(fullfile(d, 'dependencies.txt')), sprintf('GECKO_toolbox\t1.2.3'));
        end

        function exportModelKeepsFormulaOfMetaboliteWithInchi(testCase)
            % The InChI has the formula of the neutral molecule. The formula of the
            % charged metabolite in the model must be the one in the file, and an
            % InChI without formula in the model must be written too.
            m = ioSmallModel();
            m.metFormulas = {'C10H12N5O13P3'; ''};
            m.metCharges = [-4; 0];
            m.inchis = {'1S/C10H16N5O13P3/c11-8-5-9(13-2-12-8)'; '1S/H2O/h1H2'};
            m2 = ioRoundTrip(m, 'xml');
            testCase.verifyEqual(m2.metFormulas{1}, 'C10H12N5O13P3');
            testCase.verifyEqual(m2.metCharges(1), -4);
            testCase.verifyEqual(m2.inchis, m.inchis);
        end

        function yamlRoundTripKeepsSubsystemWithColon(testCase)
            m = ioSmallModel();
            m.subSystems = {'Exchange'; 'Lipid metabolism: sphingolipids'; 'Glycolysis'; 'Exchange'};
            m2 = ioRoundTrip(m, 'yml');
            testCase.verifyEqual(m2.subSystems, m.subSystems);
        end

        function yamlRoundTripKeepsTextThatNeedsQuotes(testCase)
            % Line breaks, quotes, backslashes, apostrophes, white space at the
            % ends, and texts that look like another type.
            texts = {sprintf('first line\nsecond: line'); 'a "quote" and \n \ backslash'; ''' x''s # 1 '; '1e5'};
            m = ioSmallModel();
            m.rxnNotes = texts;
            m.rxnNames = texts([2 3 4 1]);
            m2 = ioRoundTrip(m, 'yml');
            testCase.verifyEqual(m2.rxnNotes, texts);
            testCase.verifyEqual(m2.rxnNames, m.rxnNames);
        end

        function sbmlRoundTripKeepsSpecialCharactersInNotes(testCase)
            m = ioSmallModel();
            m.rxnReferences = {''; 'Smith & Jones 2010'; ''; ''};
            m.rxnNotes = {''; 'growth <5% without it, yeast''s "A > B"'; ''; ''};
            m.annotation.familyName = 'Doe'; m.annotation.givenName = 'J'; m.annotation.email = 'j@example.org';
            m.annotation.organization = 'Biology & Engineering';
            m.annotation.note = 'x < 5 & y';
            m2 = ioRoundTrip(m, 'xml');
            testCase.verifyEqual(string(m2.rxnReferences), string(m.rxnReferences));
            testCase.verifyEqual(string(m2.rxnNotes), string(m.rxnNotes));
            testCase.verifyEqual(m2.annotation.organization, m.annotation.organization);
            testCase.verifyEqual(m2.annotation.note, m.annotation.note);
        end

        function yamlRoundTripKeepsCompartmentWithoutName(testCase)
            m = ioSmallModel();
            m.mets = {'a_e'; 'a_c'}; m.metNames = {'a'; 'a'};
            m.comps = {'c'; 'e'}; m.compNames = {'cytosol'; ''}; m.metComps = [2; 1];
            m2 = ioRoundTrip(m, 'yml');
            testCase.verifyEqual(m2.comps, m.comps);
            testCase.verifyEqual(m2.metComps, m.metComps);
            m2 = ioRoundTrip(rmfield(m, 'compNames'), 'yml');
            testCase.verifyEqual(m2.compNames, m.comps);
            testCase.verifyEqual(m2.metComps, m.metComps);
        end

        function exportModelWritesFileWithoutSubsystems(testCase)
            % Empty subsystem entries give no group.
            m = ioSmallModel();
            for subSystems = {repmat({{}},4,1), {''; 'S1'; ''; ''}}
                m.subSystems = subSystems{1};
                f = [tempname '.xml'];
                evalc('exportModel(m, f);');
                testCase.assertTrue(isfile(f));
                txt = fileread(f);
                delete(f);
                testCase.verifyEqual(numel(strfind(txt, '<groups:group ')), sum(strcmp(cellfun(@char,m.subSystems,'UniformOutput',false),'S1')));
            end
        end

        function exportWithoutLibSBML(testCase)
            % The XML file needs libSBML; the other formats are written without it.
            % downloadRavenBinaries is replaced by a function that cannot provide it.
            sbmlDir = fileparts(fileparts(which('raven_sbml.TranslateSBML')));
            rmpath(sbmlDir);
            c1 = onCleanup(@() addpath(sbmlDir));
            shadow = tempname; mkdir(shadow);
            fid = fopen(fullfile(shadow,'downloadRavenBinaries.m'),'w');
            fprintf(fid,'function r=downloadRavenBinaries(varargin)\nr=[];\nerror(''RAVENtest:offline'',''%%s'',varargin{1});\nend\n');
            fclose(fid);
            addpath(shadow);
            c0 = onCleanup(@() rmpath(shadow));
            m = ioSmallModel();
            f = [tempname '.xml'];
            testCase.verifyError(@() exportModel(m,f), 'RAVENtest:offline');
            testCase.verifyError(@() importModel(fullfile(findRAVENroot(),'tutorials','data','empty.xml')), 'RAVENtest:offline');
            testCase.verifyFalse(isfile(f));
            d = tempname;
            c2 = onCleanup(@() rmdir(d,'s'));
            testCase.verifyError(@() exportForGit(m,'path',d,'formats',{'xml'},'subDirs',false), 'RAVENtest:offline');
            testCase.verifyFalse(isfolder(d));
            evalc("exportForGit(m,'path',d,'formats',{'txt','yml'},'subDirs',false)");
            testCase.verifyTrue(isfile(fullfile(d,'model.txt')) && isfile(fullfile(d,'model.yml')));
            testCase.verifySubstring(fileread(fullfile(d,'dependencies.txt')), sprintf('libSBML\tunknown'));
        end

        function exportModelAcceptsAbsentOptionalFields(testCase)
            % Without compNames and rxnNames, and with a reaction compartment that is
            % not given (NaN).
            m = rmfield(ioSmallModel(), {'compNames','rxnNames'});
            m.rxnComps = [1; NaN; 1; 1];
            m2 = ioRoundTrip(m, 'xml');
            testCase.verifyEqual(m2.rxns, m.rxns);
            testCase.verifyEqual(m2.compNames, m.comps);
            f = [tempname '.xlsx'];
            testCase.addTeardown(@() delete(f));
            m = ioSmallModel();
            m.rxnComps = [1; NaN; 1; 1]; m.geneComps = [NaN; 1; 1];
            evalc('exportToExcelFormat(m, f);');
            sheet = readcell(f, 'Sheet', 'RXNS');
            comps = sheet(2:end, strcmp(string(sheet(1,:)), 'COMPARTMENT'));
            testCase.verifyEqual(comps([1 3 4]), {'c'; 'c'; 'c'});
            testCase.verifyTrue(ismissing(comps{2}));
        end

        function exportWarnsAboutLostFields(testCase)
            % One warning names the fields that the format cannot hold; none is
            % given if these fields are empty.
            m = ioSmallModel();
            m.metSmiles = {'C'; ''};
            m.metNotes = {''; ''};
            m.unconstrained = [0; 1];
            xmlFile = [tempname '.xml'];
            ymlFile = [tempname '.yml'];
            testCase.addTeardown(@() delete(xmlFile));
            testCase.addTeardown(@() delete(ymlFile));
            lastwarn('');
            evalc('exportModel(m, xmlFile);');
            [msg, id] = lastwarn;
            testCase.verifyEqual(id, 'RAVEN:lostFields');
            testCase.verifySubstring(msg, 'metSmiles');
            testCase.verifyFalse(contains(msg, 'metNotes'));
            lastwarn('');
            evalc('writeYAMLmodel(m, ymlFile);');
            [msg, id] = lastwarn;
            testCase.verifyEqual(id, 'RAVEN:lostFields');
            testCase.verifySubstring(msg, 'unconstrained');
            testCase.verifyFalse(contains(msg, 'metSmiles'));
            m.unconstrained = [0; 0];
            lastwarn('');
            evalc('writeYAMLmodel(m, ymlFile);');
            [~, id] = lastwarn;
            testCase.verifyNotEqual(id, 'RAVEN:lostFields');
        end

        function yamlRoundTripKeepsDescription(testCase)
            m = ioSmallModel();
            m.description = 'A model: with a description';
            m2 = ioRoundTrip(m, 'yml');
            testCase.verifyEqual(m2.description, m.description);
        end

        function importModelReadsMinimisation(testCase)
            % RAVEN maximises, so a minimised objective gets the opposite sign.
            txt = ioEdgeCaseSBML(testCase);
            f = writeTempText(strrep(txt, 'fbc:type="maximize"', 'fbc:type="minimize"'), '.xml');
            testCase.addTeardown(@() delete(f));
            evalc('m = importModel(f);');
            testCase.verifyEqual(full(m.c([find(strcmp(m.rxns,'r1')) find(strcmp(m.rxns,'r2'))])), [-1; -2]);
        end

        function importModelKeepsInchikeyAndBothLinkForms(testCase)
            % InChIKeys are ordinary identifiers, http and https links can be mixed
            % and a link has a slash or a colon after the namespace.
            links = {'https://identifiers.org/inchikey/CZMRCDWAGMRECN-UGDNZRGBSA-N', ...
                'http://identifiers.org/kegg.compound/C00089', ...
                'https://identifiers.org/chebi/CHEBI:17992', ...
                'https://identifiers.org/slm:000000510'};
            f = writeTempText(ioAnnotate(ioEdgeCaseSBML(testCase), links), '.xml');
            testCase.addTeardown(@() delete(f));
            evalc('m = importModel(f);');
            miriam = m.metMiriams{strcmp(m.mets, 'm1')};
            [found, idx] = ismember({'inchikey','kegg.compound','chebi','slm'}, miriam.name);
            testCase.assertTrue(all(found));
            testCase.verifyEqual(miriam.value(idx), ...
                {'CZMRCDWAGMRECN-UGDNZRGBSA-N'; 'C00089'; 'CHEBI:17992'; '000000510'});
        end

        function importModelReadsTaxonomyAmongOtherLinks(testCase)
            % The annotation of the model links to several databases, and one link
            % is not of identifiers.org.
            txt = ioEdgeCaseSBML(testCase);
            li = @(x) ['<rdf:li rdf:resource="' x '"/>'];
            annotation = ['<annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" ' ...
                'xmlns:bqbiol="http://biomodels.net/biology-qualifiers/"><rdf:Description rdf:about="#edge">' ...
                '<bqbiol:is><rdf:Bag>' li('https://identifiers.org/bigg.model/iJO1366') li('https://example.org/x') ...
                li('https://identifiers.org/taxonomy/511145') '</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation>'];
            f = writeTempText(strrep(txt, '<listOfUnitDefinitions>', [annotation '<listOfUnitDefinitions>']), '.xml');
            testCase.addTeardown(@() delete(f));
            evalc('m = importModel(f);');
            testCase.verifyEqual(m.annotation.taxonomy, 'taxonomy/511145');
        end

        function importModelReadsSubsystemOfNotesAndGroupOnce(testCase)
            % A reaction with its subsystem in the notes and in a group; the group
            % also has a member that is not a reaction.
            txt = ioEdgeCaseSBML(testCase);
            txt = strrep(txt, 'level="3" version="1" fbc:required="false"', ['level="3" version="1" fbc:required="false" ' ...
                'xmlns:groups="http://www.sbml.org/sbml/level3/version1/groups/version1" groups:required="false"']);
            group = ['<groups:listOfGroups><groups:group groups:id="g_sub" groups:kind="partonomy" groups:name="Sucrose metabolism">' ...
                '<groups:listOfMembers><groups:member groups:idRef="M_m1"/><groups:member groups:idRef="R_r1"/>' ...
                '<groups:member groups:idRef="R_r2"/></groups:listOfMembers></groups:group></groups:listOfGroups>'];
            f = writeTempText(strrep(txt, '</model>', [group '</model>']), '.xml');
            testCase.addTeardown(@() delete(f));
            evalc('m = importModel(f);');
            testCase.verifyEqual(sort(reshape(m.subSystems{strcmp(m.rxns,'r1')},[],1)), ...
                {'Starch and sucrose metabolism'; 'Sucrose metabolism'});
            testCase.verifyEqual(reshape(m.subSystems{strcmp(m.rxns,'r2')},[],1), {'Sucrose metabolism'});
        end

        function sbmlRoundTripKeepsShortNamesAndNote(testCase)
            % The label of a gene without short name is its id: it is not read as a
            % short name. The note that exportModel adds is not read as a note.
            m = ioSmallModel();
            m.genes{1} = 'YAL001C-A';
            m.grRules = {''; '(YAL001C-A and G2) or G3'; 'YAL001C-A'; ''};
            m2 = ioRoundTrip(m, 'xml');
            testCase.verifyEqual(m2.genes, m.genes);
            testCase.verifyEqual(string(m2.grRules), string(m.grRules));
            testCase.verifyFalse(isfield(m2, 'geneShortNames'));
            testCase.verifyFalse(isfield(m2, 'annotation'));
            m.geneShortNames = {''; 'ABC1'; ''};
            m2 = ioRoundTrip(m, 'xml');
            testCase.verifyEqual(m2.geneShortNames, m.geneShortNames);
        end

        function readYAMLmodelKeepsKcatPerReaction(testCase)
            % One ec reaction catalysed by a complex of two enzymes.
            m = ioSmallModel();
            m.ec = struct('geckoLight',false,'rxns',{{'R1'}},'kcat',10,'source',{{'brenda'}}, ...
                'notes',{{''}},'eccodes',{{'1.1.1.1'}},'genes',{{'G1';'G2'}},'enzymes',{{'P1';'P2'}}, ...
                'mw',[50000;40000],'sequence',{{'MA';'MC'}},'concs',[NaN;NaN],'rxnEnzMat',[1 1]);
            m2 = ioRoundTrip(m, 'yml');
            testCase.verifyEqual(m2.ec.kcat, 10);
            testCase.verifyEqual(full(m2.ec.rxnEnzMat), [1 1]);
            testCase.verifyEqual(m2.ec.eccodes, {'1.1.1.1'});
        end

        function readYAMLmodelSkipsNotesAndAnnotationOfCobrapyModel(testCase)
            % cobrapy writes notes and annotation of the model after the
            % compartments, and notes of genes.
            m = ioSmallModel();
            f = [tempname '.yml'];
            evalc('writeYAMLmodel(m, f);');
            txt = fileread(f);
            delete(f);
            txt = strrep(txt, sprintf('    - id: G1\n'), sprintf('    - id: G1\n    - notes: !!omap\n      - name: other\n'));
            txt = [txt sprintf(['- notes: !!omap\n  - curator: someone\n- annotation: !!omap\n' ...
                '  - taxonomy: ''511145''\n- version: ''1.2''\n'])];
            f = writeTempText(txt, '.yml');
            testCase.addTeardown(@() delete(f));
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.comps, m.comps);
            testCase.verifyEqual(m2.genes, m.genes);
            testCase.verifyFalse(isfield(m2, 'geneShortNames'));
            testCase.verifyEqual(m2.version, '1.2');
        end

        function readYAMLmodelFillsMissingBounds(testCase)
            % A reaction without a bound gets the lowest or highest one of the
            % model, at any position.
            m = ioSmallModel();
            m.lb = [-10; 0; 0; 0]; m.rev(1) = 1;
            f = [tempname '.yml'];
            evalc('writeYAMLmodel(m, f);');
            lines = splitlines(fileread(f));
            delete(f);
            isLB = find(startsWith(lines, '    - lower_bound:'));
            isUB = find(startsWith(lines, '    - upper_bound:'));
            lines([isLB([2 4]); isUB(1)]) = [];
            f = writeTempText(strjoin(lines, newline), '.yml');
            testCase.addTeardown(@() delete(f));
            evalc('m2 = readYAMLmodel(f);');
            testCase.verifyEqual(m2.lb, [-10; -10; 0; -10]);
            testCase.verifyEqual(m2.ub, 1000*ones(4,1));
        end

        function writeExcelWritesInfinityAsText(testCase)
            f = [tempname '.xlsx']; d = tempname;
            testCase.addTeardown(@() delete(f));
            testCase.addTeardown(@() rmdir(d, 's'));
            s.name = 'A "quoted" name'; s.data = {Inf, -Inf, 2.5};
            writeExcel(f, s);
            unzip(f, d);
            xml = fileread(fullfile(d, 'xl', 'worksheets', 'sheet1.xml'));
            testCase.verifyEqual(regexp(xml, '<v>([^<]*)</v>', 'tokens'), {{'2.5'}});
            raw = readcell(f);
            testCase.verifyEqual(string(raw(1:2)), ["Inf" "-Inf"]);
            testCase.verifyEqual(sheetnames(f), "A ""quoted"" name");
        end

        function exportToExcelFormatWritesFormulaOfMetaboliteWithInchi(testCase)
            m = ioSmallModel();
            m.metFormulas = {'H2O'; 'CO2'};
            m.inchis = {'1S/H2O/h1H2'; ''};
            f = [tempname '.xlsx'];
            testCase.addTeardown(@() delete(f));
            evalc('exportToExcelFormat(m, f);');
            sheet = readcell(f, 'Sheet', 'METS');
            testCase.verifyEqual(sheet(2:3, strcmp(string(sheet(1,:)), 'COMPOSITION')), {'H2O'; 'CO2'});
        end

        function checkFileExistenceReadsHomeFolder(testCase)
            % MATLAB opens a path that starts with ~/, so the RAVEN functions do too.
            testCase.assumeFalse(ispc, 'The notation ~/ is for Linux and macOS');
            f = writeTempText('x', '.txt');
            testCase.addTeardown(@() delete(f));
            p = ['~/' repmat('../',1,20) f(2:end)];
            testCase.assumeTrue(isfile(p));
            testCase.verifyTrue(isfile(checkFileExistence(p, 1)));
            testCase.verifyEqual(checkFileExistence('~/new.xml', 1, true, false), [getenv('HOME') '/new.xml']);
        end

        function writeExcelKeepsTextWithEntities(testCase)
            f = [tempname '.xlsx']; testCase.addTeardown(@() delete(f));
            texts = {'R&amp;D'; 'a & b <c>'};
            writeExcel(f, struct('name','S','header',{{'text'}},'data',{texts}));
            testCase.verifyEqual(readcell(f, 'Sheet', 'S', 'Range', 'A2:A3'), texts);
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

function m=ioSmallModel()
% a -> b by two reactions, with one exchange reaction per metabolite
m.id='small'; m.name='small model';
m.rxns={'EX_a';'R1';'R2';'EX_b'};
m.rxnNames={'a exchange';'conversion one';'conversion two';'b exchange'};
m.mets={'a_c';'b_c'}; m.metNames={'a';'b'}; m.metComps=[1;1];
m.S=sparse([1 -1 -1 0;0 1 1 -1]);
m.lb=zeros(4,1); m.ub=1000*ones(4,1); m.rev=zeros(4,1);
m.c=[0;0;0;1]; m.b=zeros(2,1);
m.comps={'c'}; m.compNames={'cytosol'};
m.genes={'G1';'G2';'G3'};
m.grRules={'';'(G1 and G2) or G3';'G1';''};
m.rxnGeneMat=sparse([0 0 0;1 1 1;1 0 0;0 0 0]);
end

function m2=ioRoundTrip(m,format)
% Write a model to a temporary file and read it back.
f=[tempname '.' format];
cleanup=onCleanup(@() delete(f));
if strcmp(format,'yml')
    evalc('writeYAMLmodel(m,f);');
    evalc('m2=readYAMLmodel(f);');
else
    evalc('exportModel(m,f);');
    evalc('m2=importModel(f);');
end
end

function f=writeTempText(text,extension)
f=[tempname extension];
fid=fopen(f,'w');
fwrite(fid,text);
fclose(fid);
end

function txt=ioEdgeCaseSBML(testCase)
txt=fileread(fullfile(testCase.ravenRoot,'tests','function_tests','test_data','importModelEdgeCases.xml'));
end

function txt=ioAnnotate(txt,links)
% Give the first species an annotation with links.
old='fbc:chemicalFormula="C12H22O11" fbc:charge="0"/>';
links=strcat('<rdf:li rdf:resource="',links,'"/>');
new=[old(1:end-2) '><annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" ' ...
    'xmlns:bqbiol="http://biomodels.net/biology-qualifiers/"><rdf:Description rdf:about="#M_m1"><bqbiol:is>' ...
    '<rdf:Bag>' links{:} '</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation></species>'];
txt=strrep(txt,old,new);
end
