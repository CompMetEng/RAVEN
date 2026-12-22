classdef tLipids < RavenTestCase
% tLipids  Tests for the lipid-model conversion functions in lipids/.
%
%   The fixture in test_data/lipids is a toy pooled model with two lyso classes, one
%   diacyl class and one acylation reaction, with its lipid config and profile.

    methods (TestMethodSetup)

        function silenceChainBalanceWarning(testCase)
            % the abundances of the toy fixture do not balance; the tests that look at the warning switch it on
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('slimer:chainBalance'));
        end

    end

    methods (Test)

        function readLipidConfigReadsSectionAndTables(testCase)
            config = readLipidConfig(tLipids.configFile(testCase));
            testCase.verifyEqual(config.defaultCondition, 'REF');
            testCase.verifyEqual(config.pooledBiomassRxn, 'r_0003');
            testCase.verifyEqual(config.slimeLayer.chain_rxn, 'r_9002');
            testCase.verifyEqual({config.chains.label}, {'16:0', '18:1'});
            testCase.verifyEqual(config.chains(1).acylCoa, {'s_0006'});
            testCase.verifyEmpty(config.chains(1).fattyAcid);
            testCase.verifyEqual(config.chains(2).formula, 'C18H34O2');
            testCase.verifyEqual(numel(config.pools), 1);
            testCase.verifyEqual(config.pools(1).kind, 'acyl_coa');
            testCase.verifyEqual(config.pools(1).comp, 'c');
            testCase.verifyEqual(config.pools(1).rxn, 'r_0001');
            testCase.verifyEqual({config.classes.name}, {'lyso A', 'lyso B', 'diacyl'});
            testCase.verifyEqual([config.classes.positions], [1 1 2]);
            testCase.verifyEqual(config.classes(3).nameStyle, 'positional');
            testCase.verifyEqual(config.classes(3).formula, 'C4R2');
            testCase.verifyEqual(numel(config.species), 8);
            diacyl = config.species(strcmp({config.species.lipidClass}, 'diacyl'));
            testCase.verifyEqual(diacyl(2).chains, {'18:1', '16:0'});
            testCase.verifyEqual(diacyl(2).parentMet, 's_0003');
            testCase.verifyEqual(config.reactions(1).chains, '16:0;18:1');
            testCase.verifyEqual(config.reactions(1).name, 'acylation (16:0;18:1)');
            testCase.verifyEmpty(config.exceptions);
        end

        function readLipidConfigReadsAbundances(testCase)
            config = readLipidConfig(tLipids.configFile(testCase));
            testCase.verifyEqual(numel(config.chainAbundance), 4);
            pick = strcmp({config.chainAbundance.key}, '18:1') ...
                & strcmp({config.chainAbundance.condition}, 'HIGH');
            testCase.verifyEqual(config.chainAbundance(pick).value, 0.75, 'AbsTol', 1e-15);
            testCase.verifyEqual(numel(config.classAbundance), 4);
        end

        function setLipidCompositionMatchesPython(testCase)
            % pooled_high.yml is the output of raven_toolbox.lipids.set_lipid_composition
            % for the condition HIGH.
            data = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'lipids');
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            expected = readYAMLmodel(fullfile(data, 'pooled_high.yml'));
            out = setLipidComposition(pooled, config, 'HIGH');
            testCase.verifyEqual(full(out.S), full(expected.S), 'AbsTol', 1e-12);
            % the lipid pseudoreaction takes mmol per gDW: abundance / (mass / 1000)
            col = strcmp(out.rxns, 'r_0003');
            testCase.verifyEqual(full(out.S(strcmp(out.mets, 's_0008'), col)), 1);
            testCase.verifyLessThan(full(out.S(strcmp(out.mets, 's_0003'), col)), 0);
        end

        function setLipidCompositionDefaultsToDefaultCondition(testCase)
            data = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'lipids');
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            a = setLipidComposition(pooled, config);
            b = setLipidComposition(pooled, config, 'REF');
            testCase.verifyEqual(full(a.S), full(b.S));
        end

        function setLipidCompositionErrorsOnMissingCondition(testCase)
            data = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'lipids');
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            testCase.verifyError(@() setLipidComposition(pooled, config, 'NOPE'), ...
                'chainFractions:missingAbundance');
        end

        function chainFractionsSumToOne(testCase)
            data = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'lipids');
            config = readLipidConfig(fullfile(data, 'config.yml'));
            f = chainFractions(config, 'HIGH');
            testCase.verifyEqual(sum(f), 1, 'AbsTol', 1e-14);
            % 16:0 (256.414 g/mol) at 0.25 and 18:1 (282.468 g/mol) at 0.75 g/gDW
            molar = [0.25 / 0.256414, 0.75 / 0.282468];
            testCase.verifyEqual(f', molar / sum(molar), 'RelTol', 1e-4);
        end

        function slimerMatchesPython(testCase)
            % slime.yml is the output of raven_toolbox.lipids.slimer on pooled.yml.
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            expected = readYAMLmodel(fullfile(data, 'slime.yml'));
            out = slimer(pooled, config, 'verbose', false);
            report = diffModels(out, expected);
            testCase.verifyTrue(report.equal, strjoin(report.differences, newline));
        end

        function slimerExpandsByChainBalance(testCase)
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            out = slimer(readYAMLmodel(fullfile(data, 'pooled.yml')), config, 'verbose', false);
            testCase.verifyFalse(ismember('r_0001', out.rxns));      % the pooling reaction
            testCase.verifyFalse(ismember('s_0004', out.mets));      % the pooled acyl-CoA
            % the acylation has one expansion per diacyl configuration, named by the table
            testCase.verifyTrue(ismember('r_0002', out.rxns));
            expanded = startsWith(out.rxns, 'slr_') | strcmp(out.rxns, 'r_0002');
            testCase.verifyEqual(nnz(expanded), 4);
            testCase.verifyEqual(out.rxnNames{strcmp(out.rxns, 'r_0002')}, 'acylation (16:0;18:1)');
            met = strcmp(out.mets, 'slm_0003_160_181');
            testCase.verifyEqual(out.metFormulas{met}, 'C36H64');
            testCase.verifyEqual(out.metNames{strcmp(out.mets, 'slm_0001_181')}, 'lyso A (18:1)');
        end

        function slimerMatchesPythonOnYeastGEM(testCase)
            % LIPIDS_PARITY_DIR holds config.yml (with its tables), pooled.yml and slime.yml, the
            % pooled yeast-GEM model and the SLIME model that raven_toolbox.lipids.slimer builds
            % from it.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            expected = readYAMLmodel(fullfile(dataDir, 'slime.yml'));
            out = slimer(pooled, config, 'verbose', false);
            report = diffModels(out, expected, 'maxPerCategory', 10);
            testCase.verifyTrue(report.equal, strjoin(report.differences, newline));
        end

        function slimerRefusesExistingCreatedIds(testCase)
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            mta.mets = {'slm_0003_160_181'};
            mta.metNames = {'taken'};
            mta.compartments = {'c'};
            pooled = addMets(pooled, mta);
            testCase.verifyError(@() slimer(pooled, config, 'verbose', false), 'slimer:existingIds');
        end

        function checkLipidConfigAcceptsMatchingConfig(testCase)
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            problems = checkLipidConfig(pooled, config);
            testCase.verifyClass(problems, 'cell');
            testCase.verifyEmpty(problems);
        end

        function checkLipidConfigListsEveryProblem(testCase)
            % the messages and their order are those of raven_toolbox.lipids.validate_config
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            config.species(1).metId = 's_0101';
            config.species(1).parentMet = 's_9999';
            config.species(1).splitRxnId = 'r_0001';
            config.species(2).metId = 's_0002';
            config.reactions(1).parentRxn = 'r_9999';
            config.classes(1).backboneMet = 's_9998';
            config.classes(1).biomassMet = 's_9997';
            config.classes(1).transportRxn = 'r_9998';
            expected = { ...
                'species s_0101: parent metabolite s_9999 is not in the model'; ...
                'species s_0101: split reaction r_0001 is in the model'; ...
                'species s_0002: id is in the model, but class ''lyso B'' is not a metabolite class'; ...
                'reaction r_0002: parent reaction r_9999 is not in the model'; ...
                'reaction r_0002 is in the model'; ...
                'class lyso A: metabolite s_9998 is not in the model'; ...
                'class lyso A: metabolite s_9997 is not in the model'; ...
                'class lyso A: transport reaction r_9998 is not in the model'};
            testCase.verifyEqual(checkLipidConfig(pooled, config), expected);
        end

        function checkLipidConfigNeedsMetabolitesOfKeptClasses(testCase)
            % the species of a class with the name style metabolite are metabolites of the pooled model
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            isB = strcmp({config.species.lipidClass}, 'lyso B');
            config.classes(strcmp({config.classes.name}, 'lyso B')).nameStyle = 'metabolite';
            [config.species(isB).metId] = deal('s_0006', 's_9996');
            testCase.verifyEqual(checkLipidConfig(pooled, config), ...
                {'species s_9996: id is not in the model, but class ''lyso B'' is a metabolite class'});
        end

        function checkLipidConfigRunsWithoutTables(testCase)
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            config.species = config.species([]);
            config.reactions = config.reactions([]);
            config.classes = config.classes([]);
            testCase.verifyEmpty(checkLipidConfig(pooled, config));
        end

        function readLipidConfigReadsQuotedTableFields(testCase)
            % Python's csv writer quotes a field with a quote, a tab or a line break
            folder = tempname;
            mkdir(fullfile(folder, 'lipids'));
            testCase.addTeardown(@() rmdir(folder, 's'));
            copyfile(fullfile(tLipids.dataFolder(testCase), 'config.yml'), folder);
            copyfile(fullfile(tLipids.dataFolder(testCase), 'lipids', '*.tsv'), ...
                fullfile(folder, 'lipids'));
            fid = fopen(fullfile(folder, 'lipids', 'reactions.tsv'), 'w');
            fprintf(fid, ['parent_rxn\tchains\trxn_id\tname\tgpr\tnote\r\n' ...
                'r_0002\t16:0;18:1\tr_0002\t"acyl ""A"" (16:0)\tx"\t\t"two\nlines"\r\n' ...
                '\n']);
            fclose(fid);
            config = readLipidConfig(fullfile(folder, 'config.yml'));
            testCase.verifyEqual(numel(config.reactions), 1);
            testCase.verifyEqual(config.reactions(1).name, sprintf('acyl "A" (16:0)\tx'));
            testCase.verifyEqual(config.reactions(1).gpr, '');
            testCase.verifyEqual(config.reactions(1).note, sprintf('two\nlines'));
        end

        function slimerRunsWithoutPoolsAndClasses(testCase)
            % a config that has chains and abundances only: the layer is added, nothing expands
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            config.pools = config.pools([]);
            config.reactions = config.reactions([]);
            config.classes = config.classes([]);
            config.species = config.species([]);
            for i = 1:numel(config.chains)
                config.chains(i).acylCoa = {};
            end
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            out = slimer(pooled, config, 'verbose', false);
            testCase.verifyTrue(all(ismember({'r_9001', 'r_9002', 'r_9003', 'r_9004'}, out.rxns)));
            testCase.verifyEqual(numel(out.rxns), numel(pooled.rxns) + 4);
        end

        function slimerAmbiguityIsStrictByDefault(testCase)
            % lyso A + lyso B -> diacyl: the chain of the second lyso class at either position
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            config.reactions = config.reactions([]);
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            col = strcmp(pooled.rxns, 'r_0002');
            pooled.S(:, col) = 0;
            pooled.S(strcmp(pooled.mets, 's_0001'), col) = -1;
            pooled.S(strcmp(pooled.mets, 's_0002'), col) = -1;
            pooled.S(strcmp(pooled.mets, 's_0003'), col) = 1;
            testCase.verifyError(@() slimer(pooled, config, 'verbose', false), 'slimer:cannotExpand');
            out = slimer(pooled, config, 'ambiguity', 'first', 'verbose', false);
            testCase.verifyEqual(nnz(startsWith(out.rxns, 'slr_') | strcmp(out.rxns, 'r_0002')), 4);
        end

        function lipidMassesAgreeWithBiomassMasses(testCase)
            % The lipid functions and getBiomassFractions keep separate tables of atomic masses;
            % the molar chain fractions must come out the same as from the biomass masses.
            formulas = {'C12H23NO4PS', 'C5H9Fe2K3Na4Cl5Mn6Zn7Ca8Mg9Cu10'};
            mass = zeros(1, 2);
            for i = 1:2
                m.rxns = {'r'}; m.rxnNames = {'x'}; m.mets = {'a'; 'b'};
                m.metFormulas = {formulas{i}; ''}; m.S = sparse([-1; 1]);
                cfg.biomass_rxn = 'r'; cfg.proton_met = 'b';
                cfg.components = {struct('name', 'x', 'pseudoreaction_name', 'x', ...
                    'mass_strategy', 'mw')};
                f = getBiomassFractions(m, cfg);
                mass(i) = f.x * 1000;
            end
            config = struct();
            config.chains = struct('label', {'16:0', '18:1'}, 'formula', formulas);
            config.chainAbundance = struct('key', {'16:0', '18:1'}, 'condition', {'C', 'C'}, ...
                'value', {0.3, 0.7});
            fraction = chainFractions(config, 'C');
            molar = [0.3 / mass(1), 0.7 / mass(2)];
            testCase.verifyEqual(fraction', molar / sum(molar), 'RelTol', 1e-12);
        end

        function readLipidConfigErrorsWithoutSection(testCase)
            f = [tempname '.yml'];
            fid = fopen(f, 'w'); fprintf(fid, 'other: 1\n'); fclose(fid);
            cleanup = onCleanup(@() delete(f));
            testCase.verifyError(@() readLipidConfig(f), 'readLipidConfig:noSection');
        end

        function readLipidProfileKeepsNames(testCase)
            profile = readLipidProfile(tLipids.configFile(testCase));
            testCase.verifyEqual(profile.slimeLayer.lipid_met, 's_0008');
            testCase.verifyEqual(profile.excludedClasses, {'lyso B'});
            testCase.verifyEqual({profile.chainNames.label}, {'16:0', '18:1'});
            testCase.verifyEqual(profile.chainNames(2).fattyAcid, 'oleate');
            testCase.verifyEqual(profile.chainNames(1).acylCoa, {'acyl-CoA 16:0'});
            testCase.verifyEqual(profile.lookupClasses(1).class, 'lyso A');
            testCase.verifyEqual(profile.lookupClasses(1).template, 'lyso A {fatty_acid}');
            testCase.verifyEqual(profile.mergeNames(1).name, 'merged, name');
            testCase.verifyEqual(profile.mergeNames(1).members, {'a (1)', 'b (2)'});
        end

        function readLipidProfileErrorsWithoutSection(testCase)
            f = [tempname '.yml'];
            fid = fopen(f, 'w'); fprintf(fid, 'lipids:\n  tables: lipids/\n'); fclose(fid);
            cleanup = onCleanup(@() delete(f));
            testCase.verifyError(@() readLipidProfile(f), 'readLipidProfile:noSection');
        end

        function writeLipidConfigRoundTrips(testCase)
            folder = tempname;
            mkdir(folder);
            cleanup = onCleanup(@() rmdir(folder, 's'));
            copyfile(tLipids.configFile(testCase), fullfile(folder, 'config.yml'));
            config = readLipidConfig(tLipids.configFile(testCase));
            writeLipidConfig(config, fullfile(folder, 'config.yml'));
            testCase.verifyEqual(readLipidConfig(fullfile(folder, 'config.yml')), config);
            % the profile section is kept as it was
            testCase.verifyEqual(readLipidProfile(fullfile(folder, 'config.yml')), ...
                readLipidProfile(tLipids.configFile(testCase)));
            text = fileread(fullfile(folder, 'config.yml'));
            testCase.verifyEqual(numel(strfind(text, 'lipids:')), 1);
            testCase.verifyTrue(contains(text, 'label: "16:0"'));
        end

        function writeLipidConfigAppendsAndQuotesFields(testCase)
            folder = tempname;
            mkdir(folder);
            cleanup = onCleanup(@() rmdir(folder, 's'));
            config = readLipidConfig(tLipids.configFile(testCase));
            config.reactions(1).name = sprintf('a "quoted"\tname, with comma');
            config.reactions(1).note = 'line one';
            f = fullfile(folder, 'config.yml');
            fid = fopen(f, 'w'); fprintf(fid, 'other: 1\n'); fclose(fid);
            writeLipidConfig(config, f);
            text = fileread(f);
            testCase.verifyTrue(startsWith(text, sprintf('other: 1\nlipids:')));
            back = readLipidConfig(f);
            testCase.verifyEqual(back.reactions(1).name, config.reactions(1).name);
            testCase.verifyEqual(back, config);
        end

        function unslimerRefusesModelWithoutLayer(testCase)
            model = readYAMLmodel(fullfile(tLipids.dataFolder(testCase), 'slime.yml'));
            model = removeReactions(model, 'r_9001');
            profile = readLipidProfile(tLipids.configFile(testCase));
            testCase.verifyError(@() unslimer(model, profile, 'REF', 'verbose', false), ...
                'unslimer:missingLayer');
        end

        function slimerMatchesRowsByParticipantsNotByOrder(testCase)
            % The order of the rows of reactions.tsv does not change which expansion gets which
            % row. LIPIDS_PARITY_DIR holds config.yml (with its tables) and pooled.yml.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            reference = slimer(pooled, config, 'verbose', false);
            rng = RandStream('mt19937ar', 'Seed', 7);
            shuffled = config;
            shuffled.reactions = config.reactions(randperm(rng, numel(config.reactions)));
            built = slimer(pooled, shuffled, 'verbose', false);
            [found, idx] = ismember(reference.rxns, built.rxns);
            testCase.verifyTrue(all(found));
            testCase.verifyEqual(built.rxnNames(idx), reference.rxnNames);
            testCase.verifyEqual(built.grRules(idx), reference.grRules);
            testCase.verifyEqual(full(built.S(:, idx)), full(reference.S));
            % without participants the rows go out in the order of the table, as before
            for i = 1:numel(shuffled.reactions)
                shuffled.reactions(i).participants = '';
            end
            built = slimer(pooled, shuffled, 'verbose', false);
            [~, idx] = ismember(reference.rxns, built.rxns);
            testCase.verifyNotEqual(full(built.S(:, idx)), full(reference.S));
        end

        function firstModeWithoutExceptionsGivesUniqueIds(testCase)
            % Expansions of one chain key that have no row are told apart by their participants,
            % so the ids do not depend on the order of the rows.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            config.exceptions = config.exceptions([]);
            reference = slimer(pooled, config, 'ambiguity', 'first', 'verbose', false);
            testCase.verifyEqual(numel(unique(reference.rxns)), numel(reference.rxns));
            rng = RandStream('mt19937ar', 'Seed', 3);
            shuffled = config;
            shuffled.reactions = config.reactions(randperm(rng, numel(config.reactions)));
            built = slimer(pooled, shuffled, 'ambiguity', 'first', 'verbose', false);
            [found, idx] = ismember(reference.rxns, built.rxns);
            testCase.verifyTrue(all(found));
            testCase.verifyEqual(full(built.S(:, idx)), full(reference.S));
        end

        function unslimerReusesClassMetabolitesThatSkippedReactionsKeep(testCase)
            % A reaction that slimer skips keeps its pooled metabolites; unslimer adds no copies.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            profile = readLipidProfile(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            for parent = {'r_3160', 'r_3372', 'r_3845', 'r_0127'}
                config.exceptions(end+1) = struct('parentRxn', parent{1}, 'action', 'skip', ...
                    'mapping', '');
            end
            slime = slimer(pooled, config, 'verbose', false);
            back = unslimer(slime, profile, 'REF', 'verbose', false);
            testCase.verifyEqual(numel(back.mets), numel(pooled.mets));
            testCase.verifyEqual(numel(back.rxns), numel(pooled.rxns));
            describe = @(m, j) sort(strcat(m.metNames(m.S(:, j) ~= 0), '|', ...
                m.comps(m.metComps(m.S(:, j) ~= 0)), '|', ...
                arrayfun(@(c) sprintf('%.6f', c), full(m.S(m.S(:, j) ~= 0, j)), 'UniformOutput', false)));
            [~, idx] = ismember(pooled.rxns, back.rxns);
            for j = 1:numel(pooled.rxns)
                if ~isequal(describe(pooled, j), describe(back, idx(j)))
                    testCase.verifyFail(['reaction differs: ' pooled.rxns{j}]);
                end
            end
        end

        function slimerWarnsWhenChainAndClassAbundancesDisagree(testCase)
            % The chain abundances must supply the chains that the class abundances need.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            [supply, demand] = chainBalance(config, 'REF');
            testCase.verifyLessThan(abs(supply / demand - 1), 0.005);
            warning('on', 'slimer:chainBalance');
            lastwarn('');
            slimer(pooled, config, 'verbose', false);
            testCase.verifyEmpty(lastwarn);
            for i = find(strcmp({config.chainAbundance.condition}, 'REF'))
                config.chainAbundance(i).value = 1.02 * config.chainAbundance(i).value;
            end
            testCase.verifyWarning(@() slimer(pooled, config, 'verbose', false), 'slimer:chainBalance');
        end

        function balanceChainAbundanceScalesTheChainsToTheClasses(testCase)
            % The chain distribution stays as it is; only the total changes, until supply equals need.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            for i = find(strcmp({config.chainAbundance.condition}, 'REF'))
                config.chainAbundance(i).value = 1.02 * config.chainAbundance(i).value;
            end
            before = chainFractions(config, 'REF');
            [config, factor] = balanceChainAbundance(config, 'REF');
            [supply, demand] = chainBalance(config, 'REF');
            testCase.verifyEqual(supply / demand, 1, 'AbsTol', 1e-12);
            testCase.verifyTrue(factor > 0.97 && factor < 0.99);
            testCase.verifyEqual(chainFractions(config, 'REF'), before, 'AbsTol', 1e-12);
            warning('on', 'slimer:chainBalance');
            lastwarn('');
            slime = slimer(pooled, config, 'verbose', false);
            testCase.verifyEmpty(lastwarn);
            setRavenSolver('glpk');
            growth = strcmp(slime.rxns, 'r_2111');
            slime.c(:) = 0;
            slime.c(growth) = 1;
            sol = solveLP(slime);
            testCase.verifyTrue(sol.x(growth) > 0.05);
        end

        function unslimerStripsTheNamesThatSlimerGenerates(testCase)
            % An expansion without a row is named with its chains, such as '(16:0;18:1)'.
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            config = readLipidConfig(fullfile(dataDir, 'config.yml'));
            profile = readLipidProfile(fullfile(dataDir, 'config.yml'));
            pooled = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            parents = {config.reactions.parentRxn};
            single = find(cellfun(@(p) nnz(strcmp(parents, p)) == 1, parents), 3);
            config.reactions(single) = [];
            slime = slimer(pooled, config, 'verbose', false);
            testCase.verifyTrue(any(startsWith(slime.rxns, 'slr_')));
            back = unslimer(slime, profile, 'REF', 'verbose', false);
            testCase.verifyEqual(numel(back.rxns), numel(pooled.rxns));
        end

        function unslimerRoundTripsYeastGEM(testCase)
            % LIPIDS_TEST_MODEL is the published SLIME model of yeast-GEM and LIPIDS_PARITY_DIR a
            % folder with a config.yml that holds its profile. The model is converted to a pooled model and expanded
            % again: the coefficients agree within 1e-3, except the four reactions of
            % phosphatidylcholine whose published coefficients differ by 16 g/mol of chain mass,
            % and a second conversion gives the same pooled model exactly.
            modelFile = getenv('LIPIDS_TEST_MODEL');
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(modelFile, 'LIPIDS_TEST_MODEL is not set');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            published = readYAMLmodel(modelFile);
            profile = readLipidProfile(fullfile(dataDir, 'config.yml'));
            [pooled, config] = unslimer(published, profile, 'REF', 'verbose', false);
            again = slimer(pooled, config, 'REF', 'verbose', false);
            [~, ia, ib] = intersect(published.rxns, again.rxns);
            [~, ma, mb] = intersect(published.mets, again.mets);
            testCase.verifyEqual(numel(ma), numel(again.mets));
            difference = full(abs(published.S(ma, ia) - again.S(mb, ib)));
            [~, columns] = find(difference > 1e-3);
            testCase.verifyEqual(sort(published.rxns(ia(unique(columns))))', ...
                {'r_3990', 'r_3991', 'r_3994', 'r_3995'});
            testCase.verifyEqual(nnz((published.S(ma, ia) ~= 0) ~= (again.S(mb, ib) ~= 0)), 0);
            [pooled2, config2] = unslimer(again, profile, 'REF', 'verbose', false);
            testCase.verifyEqual(sort(pooled2.rxns), sort(pooled.rxns));
            [~, ia, ib] = intersect(pooled.rxns, pooled2.rxns);
            [~, ma, mb] = intersect(pooled.mets, pooled2.mets);
            testCase.verifyLessThan(max(max(full(abs(pooled.S(ma, ia) - pooled2.S(mb, ib))))), 1e-9);
            testCase.verifyEqual(numel(config2.exceptions), numel(config.exceptions));
        end

        function unslimerMatchesPythonOnYeastGEM(testCase)
            % LIPIDS_PARITY_DIR holds the config.yml (with its tables) and pooled.yml that the
            % Python unslimer wrote from the model of LIPIDS_TEST_MODEL.
            modelFile = getenv('LIPIDS_TEST_MODEL');
            dataDir = getenv('LIPIDS_PARITY_DIR');
            testCase.assumeNotEmpty(modelFile, 'LIPIDS_TEST_MODEL is not set');
            testCase.assumeNotEmpty(dataDir, 'LIPIDS_PARITY_DIR is not set');
            profile = readLipidProfile(fullfile(dataDir, 'config.yml'));
            [pooled, config] = unslimer(readYAMLmodel(modelFile), profile, 'REF', 'verbose', false);
            expected = readYAMLmodel(fullfile(dataDir, 'pooled.yml'));
            report = diffModels(pooled, expected, 'maxPerCategory', 10);
            testCase.verifyTrue(report.equal, strjoin(report.differences, newline));
            testCase.verifyEqual(tLipids.normalised(config), ...
                tLipids.normalised(readLipidConfig(fullfile(dataDir, 'config.yml'))));
        end


        function readLipidConfigReadsAnyConditionName(testCase)
            folder = tempname;
            mkdir(fullfile(folder, 'lipids'));
            testCase.addTeardown(@() rmdir(folder, 's'));
            copyfile(fullfile(tLipids.dataFolder(testCase), 'config.yml'), folder);
            copyfile(fullfile(tLipids.dataFolder(testCase), 'lipids', '*.tsv'), fullfile(folder, 'lipids'));
            table = fullfile(folder, 'lipids', 'chain_abundance.tsv');
            fid = fopen(table, 'w');
            fprintf(fid, 'chain\tN-lim, 30 C\tREF\n16:0\t0.25\t0.5\n18:1\t0.75\t0.5\n');
            fclose(fid);
            config = readLipidConfig(fullfile(folder, 'config.yml'));
            testCase.verifyEqual({config.chainAbundance.condition}, ...
                {'N-lim, 30 C', 'REF', 'N-lim, 30 C', 'REF'});
            testCase.verifyEqual([config.chainAbundance.value], [0.25 0.5 0.75 0.5]);
            % a decimal comma is refused
            fid = fopen(table, 'w');
            fprintf(fid, 'chain\tREF\n16:0\t0,5\n18:1\t0,5\n');
            fclose(fid);
            testCase.verifyError(@() readLipidConfig(fullfile(folder, 'config.yml')), 'RAVEN:badInput');
        end

        function setLipidCompositionDoesNotDependOnEarlierConditions(testCase)
            % A chain with abundance 0 in one condition is back in the pool in the next.
            data = tLipids.dataFolder(testCase);
            config = readLipidConfig(fullfile(data, 'config.yml'));
            pooled = readYAMLmodel(fullfile(data, 'pooled.yml'));
            absent = strcmp({config.chainAbundance.key}, '16:0') ...
                & strcmp({config.chainAbundance.condition}, 'REF');
            config.chainAbundance(absent).value = 0;
            ref = setLipidComposition(pooled, config, 'REF');
            testCase.verifyEqual(nnz(ref.S(:, strcmp(ref.rxns, 'r_0001'))), 2);
            expected = setLipidComposition(pooled, config, 'HIGH');
            out = setLipidComposition(ref, config, 'HIGH');
            testCase.verifyEqual(full(out.S), full(expected.S), 'AbsTol', 1e-12);
            % the expansion covers the absent chain as well
            fromRef = slimer(ref, config, 'HIGH', 'verbose', false);
            fromPooled = slimer(pooled, config, 'HIGH', 'verbose', false);
            testCase.verifyEqual(sort(fromRef.rxns), sort(fromPooled.rxns));
        end

        function chainBalanceCountsTheChainsAndNotThePositions(testCase)
            % A class with an unoccupied position needs the chains of its R groups only.
            config = readLipidConfig(tLipids.configFile(testCase));
            [supply, demand] = chainBalance(config, 'REF');
            diacyl = strcmp({config.classes.name}, 'diacyl');
            config.classes(diacyl).positions = 3;
            [supply2, demand2] = chainBalance(config, 'REF');
            testCase.verifyEqual([supply2 demand2], [supply demand], 'RelTol', 1e-12);
        end
    end

    methods (Static, Access = private)
        function c = normalised(c)
            % the orders that the two implementations do not share: rows of the abundance
            % tables, the participants of a mapping and the configurations of a reaction row
            for f = {'classAbundance', 'chainAbundance'}
                [~, order] = sort(strcat({c.(f{1}).key}, '|', {c.(f{1}).condition}));
                c.(f{1}) = c.(f{1})(order);
            end
            for i = 1:numel(c.reactions)
                c.reactions(i).chains = strjoin(sort(strsplit(c.reactions(i).chains, '|')), '|');
                c.reactions(i).participants = strjoin(sort(strsplit(c.reactions(i).participants, ',')), ',');
            end
            for i = 1:numel(c.exceptions)
                c.exceptions(i).mapping = strjoin(sort(strsplit(c.exceptions(i).mapping, ',')), ',');
            end
            [~, order] = sort(strcat({c.exceptions.parentRxn}, '|', {c.exceptions.mapping}));
            c.exceptions = c.exceptions(order);
        end

        function d = dataFolder(testCase)
            d = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'lipids');
        end

        function f = configFile(testCase)
            f = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', ...
                'lipids', 'config.yml');
        end
    end
end
