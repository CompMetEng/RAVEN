classdef tLipids < RavenTestCase
% tLipids  Tests for the lipid-model conversion functions in lipids/.
%
%   The fixture in test_data/lipids is a toy pooled model with two lyso classes, one
%   diacyl class and one acylation reaction, with its lipid config and profile.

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
            testCase.verifyEqual(numel(config.classAbundance), 2);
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

    end

    methods (Static, Access = private)
        function f = configFile(testCase)
            f = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', ...
                'lipids', 'config.yml');
        end
    end
end
