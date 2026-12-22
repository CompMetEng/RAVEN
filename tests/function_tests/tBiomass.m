classdef tBiomass < RavenTestCase
% tBiomass  Tests for the biomass-composition functions in biomass/.
%
%   The textbook E. coli model has a single lumped biomass reaction rather
%   than per-component pseudoreactions, so component-scaling functions are
%   tested on their missing-pseudoreaction error path.

    methods (Test)

        function getBiomassFractionsHandlesMissingComponents(testCase)
            cfg = testCase.biomassConfig();
            fractions = getBiomassFractions(testCase.model, cfg);
            testCase.verifyTrue(isfield(fractions, 'total'));
        end

        function getBiomassFractionsCountsRGroupsAsZeroMassByDefault(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            erg = 28*12.01 + 44*1.008 + 15.999;
            head = 10*12.01 + 18*1.008 + 14.007 + 8*15.999 + 30.974;
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.lipid, (0.05*erg + 0.02*head)/1000, 'AbsTol', 1e-12);
        end

        function getBiomassFractionsUsesMetaboliteMass(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            cfg.metabolite_mass = struct('id', {'pc_c'}, 'mass', {760});
            erg = 28*12.01 + 44*1.008 + 15.999;
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.lipid, (0.05*erg + 0.02*760)/1000, 'AbsTol', 1e-12);
            % A cell array of structs is the same
            cfg.metabolite_mass = {struct('id', 'pc_c', 'mass', 760)};
            f2 = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f2.lipid, f.lipid, 'AbsTol', 1e-12);
        end

        function getBiomassFractionsKeepsTheStrategyOffsetOfMetaboliteMass(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            cfg.components{1}.mass_strategy = 'mw_minus_water';
            cfg.metabolite_mass = struct('id', {'pc_c', 'erg_c'}, 'mass', {760, 400});
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.lipid, ...
                (0.05*(400 - 18.015) + 0.02*(760 - 18.015))/1000, 'AbsTol', 1e-12);
        end

        function getBiomassFractionsConvertsMillimolesAmongGrams(testCase)
            % pc_c is in g/gDW. erg_c is in mmol/gDW because it has a molar mass.
            [m, cfg] = tBiomass.lipidToyModel();
            cfg.components{1}.mass_strategy = 'grams';
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.lipid, 0.07, 'AbsTol', 1e-12);
            cfg.metabolite_mass = struct('id', {'erg_c'}, 'mass', {400});
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.lipid, 0.02 + 0.05*0.4, 'AbsTol', 1e-12);
        end

        function getBiomassFractionsLeavesOutTheBalancingProton(testCase)
            % The protons that balance the charge add no mass, so the fraction
            % follows the monomers and a target is reached exactly.
            [m, cfg] = tBiomass.lipidToyModel();
            m.metFormulas = {'C10H12N5O7P';'C9H12N3O8P';'';'H'};
            m.metCharges = [-2;-2;0;1];
            cfg.components{1}.mass_strategy = 'mw_minus_water';
            before = getBiomassFractions(m, cfg);
            m.S(4) = -0.14;
            after = getBiomassFractions(m, cfg);
            testCase.verifyEqual(after.lipid, before.lipid, 'AbsTol', 1e-12);
            m.S(4) = 0;
            scaled = scaleBiomassFraction(m, cfg, 'lipid', 0.05);
            testCase.verifyLessThan(scaled.S(4), 0);
            fractions = getBiomassFractions(scaled, cfg);
            testCase.verifyEqual(fractions.lipid, 0.05, 'AbsTol', 1e-12);
        end

        function getBiomassFractionsGivesAMassForAnEmptyFormula(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            m.metFormulas{1} = '';
            testCase.verifyError(@() getBiomassFractions(m, cfg), ...
                'getBiomassFractions:emptyFormula');
            cfg.metabolite_mass = struct('id', {'pc_c'}, 'mass', {760});
            f = getBiomassFractions(m, cfg);
            testCase.verifyGreaterThan(f.lipid, 0);
        end

        function getBiomassFractionsRefusesInvalidMetaboliteMass(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            for bad = {0, -1, NaN, Inf}
                cfg.metabolite_mass = struct('id', {'pc_c'}, 'mass', bad);
                testCase.verifyError(@() getBiomassFractions(m, cfg), ...
                    'getBiomassFractions:invalidMetaboliteMass');
            end
        end

        function scaleBiomassFractionUsesMetaboliteMass(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            cfg.metabolite_mass = struct('id', {'pc_c'}, 'mass', {760});
            out = scaleBiomassFraction(m, cfg, 'lipid', 0.2);
            f = getBiomassFractions(out, cfg);
            testCase.verifyEqual(f.lipid, 0.2, 'AbsTol', 1e-9);
        end

        function setGAMReturnsModel(testCase)
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            evalc(['m2 = setGAM(testCase.model, 50, biomassRxn, ' ...
                '{''ATP'',''ADP'',''H2O'',''H+'',''Phosphate''});']);
            testCase.verifyClass(m2, 'struct');
        end

        function scaleBiomassFractionErrorsOnMissingComponent(testCase)
            cfg = testCase.biomassConfig();
            testCase.verifyError(@() scaleBiomassFraction(testCase.model, cfg, ...
                'protein', 0.5), ?MException);
        end

        function scaleBiomassFractionBalancesToOne(testCase)
            [m, cfg] = tBiomass.twoComponentToyModel();
            out = scaleBiomassFraction(m, cfg, 'protein', 0.7, 'balanceOut', 'DNA');
            f = getBiomassFractions(out, cfg);
            testCase.verifyEqual(f.protein, 0.7, 'AbsTol', 1e-9);
            testCase.verifyEqual(f.DNA, 0.3, 'AbsTol', 1e-9);
        end

        function scaleBiomassFractionBalancesToTargetTotal(testCase)
            [m, cfg] = tBiomass.twoComponentToyModel();
            out = scaleBiomassFraction(m, cfg, 'protein', 0.7, 'balanceOut', 'DNA', ...
                'targetTotal', 0.9);
            f = getBiomassFractions(out, cfg);
            testCase.verifyEqual(f.protein, 0.7, 'AbsTol', 1e-9);
            testCase.verifyEqual(f.DNA, 0.2, 'AbsTol', 1e-9);
            testCase.verifyEqual(f.total, 0.9, 'AbsTol', 1e-9);
        end

        function scaleBiomassFractionRefusesNegativeBalanceAtTargetTotal(testCase)
            % Protein 0.85 balances against DNA for a total of 1, but not
            % for a total of 0.8.
            [m, cfg] = tBiomass.twoComponentToyModel();
            testCase.verifyError(@() scaleBiomassFraction(m, cfg, 'protein', 0.85, ...
                'balanceOut', 'DNA', 'targetTotal', 0.8), 'scaleBiomassFraction:negativeBalance');
        end

        function scaleBiomassFractionRefusesNegativeBalance(testCase)
            % Balancing protein 1.2 against DNA would need DNA at -0.2,
            % which would turn the DNA pseudoreaction around.
            [m, cfg] = tBiomass.twoComponentToyModel();
            testCase.verifyError(@() scaleBiomassFraction(m, cfg, 'protein', 1.2, ...
                'balanceOut', 'DNA'), 'scaleBiomassFraction:negativeBalance');
        end

        function scaleBiomassPseudoreactionErrorsOnMissingComponent(testCase)
            cfg = testCase.biomassConfig();
            testCase.verifyError(@() scaleBiomassPseudoreaction(testCase.model, cfg, ...
                'protein', 0.9), ?MException);
        end

        function scaleBiomassPseudoreactionRebalancesProton(testCase)
            % Rescaling the substrates rebalances H+ so the pseudoreaction
            % stays charge neutral.
            [m, cfg] = tBiomass.protonToyModel();
            out = scaleBiomassPseudoreaction(m, cfg, 'protein', 0.5);
            % x_c: -0.5 * charge -2 = +1, so H+ must come in at -1
            testCase.verifyEqual(full(out.S(strcmp(out.mets,'x_c'), 1)), -0.5, 'AbsTol', 1e-9);
            testCase.verifyEqual(full(out.S(strcmp(out.mets,'h_c'), 1)), -1, 'AbsTol', 1e-9);
        end

        function scaleBiomassPseudoreactionUsesTheMetaboliteName(testCase)
            % A component name with an underscore and a product name with a space
            [m, cfg] = tBiomass.protonToyModel();
            m.metNames{3} = 'big protein';
            cfg.components{1}.name = 'big_protein';
            cfg.components{1}.metabolite_name = 'big protein';
            out = scaleBiomassPseudoreaction(m, cfg, 'big_protein', 0.5);
            testCase.verifyEqual(full(out.S(strcmp(out.mets,'prot_c'), 1)), 1);
            testCase.verifyEqual(full(out.S(strcmp(out.mets,'x_c'), 1)), -0.5, 'AbsTol', 1e-9);
        end

        function scaleBiomassPseudoreactionScalesLinkedPseudoreactions(testCase)
            [m, cfg] = tBiomass.linkedToyModel();
            out = scaleBiomassPseudoreaction(m, cfg, 'backbone', 3);
            % Substrates times 3, products unchanged; y_c has charge -1, so
            % H+ becomes -6 in the linked pseudoreaction to keep it neutral.
            testCase.verifyEqual(full(out.S(:,1)), [-3; 0; 1; 0; 0], 'AbsTol', 1e-9);
            testCase.verifyEqual(full(out.S(:,2)), [0; -6; 0; -6; 1], 'AbsTol', 1e-9);
            testCase.verifyEqual(full(sum(out.S .* out.metCharges)), [0 0], 'AbsTol', 1e-9);
        end

        function getBiomassFractionsIgnoresLinkedPseudoreactions(testCase)
            [m, cfg] = tBiomass.linkedToyModel();
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.backbone, 1);
            testCase.verifyEqual(f.total, 1);
        end

        function scaleBiomassPseudoreactionLinkedAcceptsAStructArray(testCase)
            [m, cfg] = tBiomass.linkedToyModel();
            cfg.components{1}.scale_with = [cfg.components{1}.scale_with{:}];
            out = scaleBiomassPseudoreaction(m, cfg, 'backbone', 3);
            testCase.verifyEqual(full(out.S(2,2)), -6, 'AbsTol', 1e-9);
        end

        function scaleBiomassPseudoreactionLinkedMissingPseudoreaction(testCase)
            [m, cfg] = tBiomass.linkedToyModel();
            cfg.components{1}.scale_with{1}.pseudoreaction_name = 'no such reaction';
            testCase.verifyError(@() scaleBiomassPseudoreaction(m, cfg, 'backbone', 3), ...
                'scaleBiomassPseudoreaction:missingPseudoreaction');
        end

        function scaleBiomassPseudoreactionRefusesMissingProton(testCase)
            [m, cfg] = tBiomass.protonToyModel();
            cfg.proton_met = 'nohydrogen_c';
            testCase.verifyError(@() scaleBiomassPseudoreaction(m, cfg, 'protein', 0.5), ...
                'scaleBiomassPseudoreaction:missingProton');
        end

        function setGAMRefusesMissingNgamRxn(testCase)
            % The model is not changed when the NGAM reaction is not found.
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            testCase.verifyError(@() setGAM(testCase.model, 50, biomassRxn, ...
                {'ATP','ADP','H2O','H+','Phosphate'}, 'ngamRxn', 'noSuchRxn', 'ngamValue', 1), ...
                'setGAM:missingNgamRxn');
        end

        function setGAMRefusesMissingNgamRxnWithoutValue(testCase)
            % The reaction is checked whenever it is given.
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            testCase.verifyError(@() setGAM(testCase.model, 50, biomassRxn, ...
                {'ATP','ADP','H2O','H+','Phosphate'}, 'ngamRxn', 'noSuchRxn'), ...
                'setGAM:missingNgamRxn');
        end

        function setGAMTreatsEmptyNgamRxnAsNotGiven(testCase)
            % An empty id sets no NGAM and is no missing reaction.
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            cof = {'ATP','ADP','H2O','H+','Phosphate'};
            ref = setGAM(testCase.model, 50, biomassRxn, cof);
            for empty = {'', {''}, "", {'';''}}
                m = setGAM(testCase.model, 50, biomassRxn, cof, 'ngamRxn', empty{1});
                testCase.verifyEqual(m.S, ref.S);
                testCase.verifyEqual(m.lb, ref.lb);
                testCase.verifyEqual(m.ub, ref.ub);
            end
        end

        function setGAMRefusesNgamValueWithoutNgamRxn(testCase)
            % A value needs a reaction to be set on; an empty id is no reaction.
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            cof = {'ATP','ADP','H2O','H+','Phosphate'};
            testCase.verifyError(@() setGAM(testCase.model, 50, biomassRxn, cof, 'ngamValue', 2), 'RAVEN:badInput');
            testCase.verifyError(@() setGAM(testCase.model, 50, biomassRxn, cof, 'ngamRxn', '', 'ngamValue', 2), 'RAVEN:badInput');
            testCase.verifyError(@() setGAM(testCase.model, 50, biomassRxn, cof, 'ngamRxn', {''}, 'ngamValue', 2), 'RAVEN:badInput');
        end

        function getGAMIsTheAtpCoefficient(testCase)
            m = tBiomass.gamToyModel(30);
            testCase.verifyEqual(getGAM(m, 'BIO'), 30);
        end

        function getGAMNeedsOneAtpInTheReaction(testCase)
            m = tBiomass.gamToyModel(30);
            testCase.verifyError(@() getGAM(m, 'BIO', 'atpMetName', 'nothing'), 'getGAM:badGamTerm');
            testCase.verifyError(@() getGAM(m, 'NOPE'), 'getGAM:missingBiomassRxn');
        end

        function setGAMKeepOffsetsShiftsEveryTermAndKeepsTheProtonOffset(testCase)
            m = setGAM(tBiomass.gamToyModel(30), 45, 'BIO', tBiomass.gamCofactors(), ...
                'keepOffsetsOf', 'ATP');
            testCase.verifyEqual(full(m.S(:, 1)), [-5; -45; 45; -45; 45.3; 45; 1], 'AbsTol', 1e-12);
            testCase.verifyEqual(getGAM(m, 'BIO'), 45);
        end

        function setGAMWithoutKeepOffsetsSetsEveryTermToTheValue(testCase)
            m = setGAM(tBiomass.gamToyModel(30), 45, 'BIO', tBiomass.gamCofactors());
            testCase.verifyEqual(full(m.S(:, 1)), [-5; -45; 45; -45; 45; 45; 1]);
        end

        function setGAMKeepOffsetsSetsNgamToo(testCase)
            m = setGAM(tBiomass.gamToyModel(30), 45, 'BIO', tBiomass.gamCofactors(), ...
                'keepOffsetsOf', 'ATP', 'ngamRxn', 'NGAM', 'ngamValue', 2);
            testCase.verifyEqual([m.lb(2) m.ub(2)], [2 2]);
        end

        function setGAMKeepOffsetsOfMustBeACofactor(testCase)
            testCase.verifyError(@() setGAM(tBiomass.gamToyModel(30), 45, 'BIO', {'ADP'}, ...
                'keepOffsetsOf', 'ATP'), 'setGAM:badKeepOffsetsOf');
        end

        function setGAMKeepOffsetsOfNeedsOneMetaboliteOfThatName(testCase)
            m = tBiomass.gamToyModel(30);
            testCase.verifyError(@() setGAM(m, 45, 'BIO', {'nothing','ATP'}, ...
                'keepOffsetsOf', 'nothing'), 'setGAM:badGamTerm');
        end

        function scaleBiomassPseudoreactionRefusesUnknownCharge(testCase)
            % An unset charge on a participating metabolite leaves the charge
            % balance unknown. Treating it as neutral would silently write the
            % wrong proton coefficient, so the rescale must refuse instead.
            [m, cfg] = tBiomass.protonToyModel();
            m.metCharges(strcmp(m.mets,'x_c')) = NaN;
            testCase.verifyError(@() scaleBiomassPseudoreaction(m, cfg, 'protein', 0.5), ...
                'scaleBiomassPseudoreaction:unknownCharge');
        end

        function fitParametersSetsUpperBoundPerXRxn(testCase)
            % model.ub for a second xRxn must come from its own column of
            % xValues, not the first column broadcast to every xRxn (which
            % also inverts that reaction's bounds whenever its value is
            % smaller than the first column's).
            m = struct();
            m.id='t'; m.rxns={'R1';'R2';'R3';'R4'}; m.rxnNames=m.rxns;
            m.mets={'m1';'m2'}; m.metNames=m.mets; m.metComps=[1;1];
            m.comps={'c'}; m.compNames={'c'};
            m.S=sparse([1 0 -1 0; 0 1 0 -1]); % R1:=>m1  R2:=>m2  R3:m1=>  R4:m2=>
            m.lb=[0;0;0;0]; m.ub=[1000;1000;1000;1000]; m.rev=[0;0;0;0];
            m.c=[0;0;0;0]; m.b=zeros(2,1);
            m.genes={}; m.grRules={'';'';'';''}; m.rxnGeneMat=sparse(4,0);
            pos.position={[]}; pos.isNegative={[]};
            evalc(['[~,fitnessScore] = fitParameters(m, {''R1'';''R2''}, [5 7], ' ...
                '{''R3'';''R4''}, [5 7], pos, ''fitToRatio'', false);']);
            % R3/R4 are only reachable via mass balance from R1/R2's fixed
            % (lb=ub) values, so a correct fit has exactly zero residual.
            testCase.verifyEqual(fitnessScore, 0, 'AbsTol', 1e-9);
        end

        function fitParametersRuns(testCase)
            % Minimal single-parameter fit of an exchange flux. fitParameters
            % uses fminsearch (base MATLAB), not quadprog, so no toolbox guard.
            biomassRxnIdx = find(testCase.model.c == 1, 1);
            biomassRxn = testCase.model.rxns{biomassRxnIdx};
            % parameterPositions.position/isNegative are cell arrays, one cell
            % per fitted parameter, of linear S-matrix indices (see
            % fitParameters' docstring) -- fit the coefficient of the first
            % reactant in the biomass reaction.
            metIdx = find(testCase.model.S(:,biomassRxnIdx) < 0, 1);
            pos.position = {sub2ind(size(testCase.model.S), metIdx, biomassRxnIdx)};
            pos.isNegative = {true};
            evalc(['p = fitParameters(testCase.model, {biomassRxn}, 0.5, ' ...
                '{biomassRxn}, 0.5, pos);']);
            testCase.verifyNotEmpty(p);
        end


        function getBiomassFractionsReadsDecimalCounts(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            m.metFormulas{2} = 'C4.8H7.7N1.4O1.5S0.9';
            erg = 4.8*12.01 + 7.7*1.008 + 1.4*14.007 + 1.5*15.999 + 0.9*32.06;
            head = 10*12.01 + 18*1.008 + 14.007 + 8*15.999 + 30.974;
            f = getBiomassFractions(m, cfg);
            testCase.verifyEqual(f.lipid, (0.05*erg + 0.02*head)/1000, 'AbsTol', 1e-12);
        end

        function getBiomassFractionsRefusesUnreadableFormula(testCase)
            [m, cfg] = tBiomass.lipidToyModel();
            for bad = {'(C6H10O5)4', 'C2Xx'}
                m.metFormulas{2} = bad{1};
                testCase.verifyError(@() getBiomassFractions(m, cfg), ...
                    'getBiomassFractions:unknownElement');
            end
        end

        function scaleBiomassPseudoreactionRefusesUnknownProduct(testCase)
            % Scaling the product with the substrates would leave the composition as it is.
            [m, cfg] = tBiomass.protonToyModel();
            m.metNames{3} = 'Protein';
            testCase.verifyError(@() scaleBiomassPseudoreaction(m, cfg, 'protein', 0.5), ...
                'RAVEN:badInput');
        end

        function setGAMWarnsAboutCofactorsThatAreNotInTheReaction(testCase)
            m = tBiomass.gamToyModel(30);
            m.metNames{6} = 'Phosphate';
            testCase.verifyWarning(@() setGAM(m, 45, 'BIO', tBiomass.gamCofactors()), ...
                'setGAM:missingCofactor');
            m.metNames{6} = 'phosphate';
            testCase.verifyWarningFree(@() setGAM(m, 45, 'BIO', tBiomass.gamCofactors()));
        end

        function fitParametersPassesInfeasibleValues(testCase)
            % Glucose uptake is half the ATP cost and at most 10, so the search from 10
            % towards 19 passes values above 20.
            [m, pos] = atpCostModel();
            m.ub(1) = 10;
            p = fitParameters(m, {'GROWTH'}, 1, {'EX_glc'}, 9.5, pos, 'initialGuess', 10);
            testCase.verifyEqual(p, 19, 'AbsTol', 0.01);
            testCase.verifyError(@() fitParameters(m, {'GROWTH'}, 1, {'EX_glc'}, 9.5, pos, ...
                'initialGuess', 30), 'RAVEN:badInput');
        end

        function fitParametersUsesZeroAndMissingMeasurements(testCase)
            % No ethanol is measured at growth 1 and its flux is unknown at growth 2.
            [m, pos] = atpCostModel();
            [p, score] = fitParameters(m, {'GROWTH'}, [1;2], {'EX_glc';'EX_etoh'}, ...
                [2 0; 4 NaN], pos);
            testCase.verifyEqual(p, 4, 'AbsTol', 0.01);
            testCase.verifyEqual(score, 0, 'AbsTol', 1e-4);
        end
    end

    methods (Static, Access = private)
        function names = gamCofactors()
            names = {'ATP','ADP','H2O','H+','phosphate'};
        end

        function m = gamToyModel(gam)
            % Biomass pseudoreaction with GAM terms and a proton coefficient 0.3
            % above the ATP coefficient (it balances the charge of the other
            % terms), and an NGAM reaction.
            m = struct();
            m.id        = 'toy';
            m.rxns      = {'BIO';'NGAM'};
            m.rxnNames  = {'biomass';'NGAM'};
            m.mets      = {'glc_c';'atp_c';'adp_c';'h2o_c';'h_c';'pi_c';'bio_c'};
            m.metNames  = {'glucose';'ATP';'ADP';'H2O';'H+';'phosphate';'biomass'};
            m.metComps  = ones(7,1);
            m.metCharges= zeros(7,1);
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-5 0; -gam -1; gam 1; -gam -1; gam+0.3 1; gam 1; 1 0]);
            m.lb = [0;1]; m.ub = [1000;1]; m.rev = [0;0]; m.c = [1;0]; m.b = zeros(7,1);
            m.grRules = {'';''}; m.genes = {}; m.rxnGeneMat = sparse(2,0);
        end

        function [m, cfg] = twoComponentToyModel()
            % Protein and DNA pseudoreactions in grams, 0.5 g/gDW each.
            m = struct();
            m.id        = 'toy';
            m.rxns      = {'R1';'R2'};
            m.rxnNames  = {'protein pseudoreaction';'DNA pseudoreaction'};
            m.mets      = {'x_c';'y_c';'h_c';'prot_c';'dna_c'};
            m.metNames  = {'x';'y';'H+';'protein';'DNA'};
            m.metComps  = ones(5,1);
            m.metCharges= zeros(5,1);
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-0.5 0; 0 -0.5; 0 0; 1 0; 0 1]);
            m.lb = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [0;0]; m.b = zeros(5,1);
            m.grRules = {'';''}; m.genes = {}; m.rxnGeneMat = sparse(2,0);

            cfg = struct();
            cfg.biomass_rxn = 'R1';
            cfg.proton_met  = 'h_c';
            cfg.components  = {struct('name','protein', ...
                'pseudoreaction_name','protein pseudoreaction','mass_strategy','grams'), ...
                struct('name','DNA', ...
                'pseudoreaction_name','DNA pseudoreaction','mass_strategy','grams')};
        end

        function [m, cfg] = lipidToyModel()
            % A lipid class with R groups in its formula (pc_c), ergosterol
            % (erg_c) and a proton, in one pseudoreaction in mmol.
            m = struct();
            m.id        = 'toy';
            m.rxns      = {'R1'};
            m.rxnNames  = {'lipid pseudoreaction'};
            m.mets      = {'pc_c';'erg_c';'lipid_c';'h_c'};
            m.metNames  = {'phosphatidylcholine';'ergosterol';'lipid';'H+'};
            m.metFormulas = {'C10H18NO8PR2';'C28H44O';'';''};
            m.metComps  = ones(4,1);
            m.metCharges= [0;0;0;1];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-0.02; -0.05; 1; 0]);
            m.lb = 0; m.ub = 1000; m.rev = 0; m.c = 0; m.b = zeros(4,1);
            m.grRules = {''}; m.genes = {}; m.rxnGeneMat = sparse(1,0);

            cfg = struct();
            cfg.biomass_rxn = 'R1';
            cfg.proton_met  = 'h_c';
            cfg.components  = {struct('name','lipid', ...
                'pseudoreaction_name','lipid pseudoreaction','mass_strategy','mw')};
        end

        function [m, cfg] = linkedToyModel()
            % Component 'backbone' (R1: x_c -> lipid backbone, 1 g/gDW) with a linked
            % pseudoreaction R2: 2 y_c + 2 h_c -> lipid chain. y_c has charge -1.
            m = struct();
            m.id        = 'toy';
            m.rxns      = {'R1';'R2'};
            m.rxnNames  = {'backbone pseudoreaction';'chain pseudoreaction'};
            m.mets      = {'x_c';'y_c';'bb_c';'h_c';'ch_c'};
            m.metNames  = {'x';'y';'lipid backbone';'H+';'lipid chain'};
            m.metComps  = ones(5,1);
            m.metCharges= [0;-1;0;1;0];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-1 0; 0 -2; 1 0; 0 -2; 0 1]);
            m.lb = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [1;0]; m.b = zeros(5,1);
            m.grRules = {'';''}; m.genes = {}; m.rxnGeneMat = sparse(2,0);

            cfg = struct();
            cfg.biomass_rxn = 'R1';
            cfg.proton_met  = 'h_c';
            cfg.components  = {struct('name','backbone', ...
                'pseudoreaction_name','backbone pseudoreaction', ...
                'mass_strategy','grams', ...
                'metabolite_name','lipid backbone', ...
                'scale_with',{{struct('pseudoreaction_name','chain pseudoreaction', ...
                                      'metabolite_name','lipid chain')}})};
        end

        function [m, cfg] = protonToyModel()
            % One pseudoreaction: x_c -> protein, with h_c available to carry
            % the charge balance.
            m = struct();
            m.id        = 'toy';
            m.rxns      = {'R1'};
            m.rxnNames  = {'protein pseudoreaction'};
            m.mets      = {'x_c';'h_c';'prot_c'};
            m.metNames  = {'x';'h';'protein'};
            m.metComps  = [1;1;1];
            m.metCharges= [-2;1;0];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-1;0;1]);
            m.lb = 0; m.ub = 1000; m.rev = 0; m.c = 1; m.b = zeros(3,1);
            m.grRules = {''}; m.genes = {}; m.rxnGeneMat = sparse(1,0);

            cfg = struct();
            cfg.biomass_rxn = 'R1';
            cfg.proton_met  = 'h_c';
            cfg.components  = {struct('name','protein', ...
                'pseudoreaction_name','protein pseudoreaction', ...
                'mass_strategy','mw')};
        end
    end

    methods (Access = private)
        function cfg = biomassConfig(testCase)
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            cfg.biomass_rxn = biomassRxn;
            cfg.proton_met = 'h_c';
            cfg.components = {struct('name','protein', ...
                'pseudoreaction_name','no_such_pseudoreaction','mass_strategy','mw')};
        end
    end
end

function [m, pos] = atpCostModel()
% Growth costs ATP (the parameter at pos), glucose gives 2 ATP or 2 ethanol, and the
% glucose uptake is minimised.
m = struct();
m.id = 'toy';
m.rxns = {'EX_glc';'GLYC';'GROWTH';'FERM';'EX_etoh'}; m.rxnNames = m.rxns;
m.mets = {'glc';'atp';'etoh'}; m.metNames = m.mets; m.metComps = [1;1;1];
m.comps = {'c'}; m.compNames = {'cytosol'};
m.S = sparse([1 -1 0 -1 0; 0 2 -10 0 0; 0 0 0 2 -1]);
m.lb = zeros(5,1); m.ub = 1000*ones(5,1); m.rev = zeros(5,1);
m.c = [-1;0;0;0;0]; m.b = zeros(3,1);
m.genes = {}; m.grRules = repmat({''},5,1); m.rxnGeneMat = sparse(5,0);
pos.position = {sub2ind(size(m.S), 2, 3)};
pos.isNegative = {true};
end
