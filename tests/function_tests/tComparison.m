classdef tComparison < RavenTestCase
% tComparison  Tests for the multi-model comparison functions in comparison/.

    methods (Test)

        function compareMultipleModelsRuns(testCase)
            modelA = testCase.model; modelA.id = 'modelA';
            modelB = removeReactions(testCase.model, testCase.model.rxns(1:5), ...
                true, true, true); modelB.id = 'modelB';
            evalc('cs = compareMultipleModels({modelA, modelB});');
            testCase.verifyClass(cs, 'struct');
        end

        function compareMultipleModelsReportsIdentityOverlap(testCase)
            % Covers the overlap comparison merged in from the now-removed
            % compareRxnsGenesMetsComps: rxns/mets/genes/eccodes/metNames/equ/uEqu.
            modelA = testCase.model; modelA.id = 'modelA';
            removedRxn = testCase.model.rxns{1};
            modelB = removeReactions(testCase.model, testCase.model.rxns(1), ...
                true, true, true); modelB.id = 'modelB';
            evalc('cs = compareMultipleModels({modelA, modelB});');
            for field = {'rxns','mets','genes','eccodes','metNames','equ','uEqu'}
                testCase.verifyTrue(isfield(cs, field{1}));
                testCase.verifyTrue(isfield(cs.(field{1}), 'comparison'));
                testCase.verifyTrue(isfield(cs.(field{1}), 'nElements'));
            end
            % modelA has one more reaction than modelB, so the rxns overlap must
            % show a combination where only modelA is included.
            onlyA = cs.rxns.comparison(:,1) & ~cs.rxns.comparison(:,2);
            testCase.verifyTrue(any(cs.rxns.nElements(onlyA) > 0));
            testCase.verifyTrue(any(strcmp(modelA.rxns, removedRxn)));
        end

        function diffModelsEqualToItself(testCase)
            r = diffModels(testCase.model, testCase.model);
            testCase.verifyTrue(r.equal);
            testCase.verifyEmpty(r.differences);
        end

        function diffModelsDetectsDroppedReaction(testCase)
            modelB = removeReactions(testCase.model, testCase.model.rxns(1), ...
                true, true, true);
            r = diffModels(testCase.model, modelB);
            testCase.verifyFalse(r.equal);
            testCase.verifyTrue(ismember(testCase.model.rxns{1}, r.rxnsOnlyInA));
            testCase.verifyTrue(any(contains(r.differences, 'reactions only in A')));
        end

        function diffModelsDetectsBoundDifference(testCase)
            modelB = testCase.model;
            modelB.lb(1) = modelB.lb(1) - 42;
            r = diffModels(testCase.model, modelB);
            testCase.verifyFalse(r.equal);
            testCase.verifyTrue(any(contains(r.differences, 'bounds')));
        end

        function diffModelsStoichWithinToleranceIsEqual(testCase)
            modelB = testCase.model;
            nz = find(modelB.S(:,1), 1);
            modelB.S(nz,1) = modelB.S(nz,1) + 1e-12;
            r = diffModels(testCase.model, modelB, 'stoichTol', 1e-9);
            testCase.verifyTrue(r.equal);
        end

        function diffModelsStoichOutsideToleranceIsNotEqual(testCase)
            modelB = testCase.model;
            nz = find(modelB.S(:,1), 1);
            modelB.S(nz,1) = modelB.S(nz,1) + 5;
            r = diffModels(testCase.model, modelB);
            testCase.verifyFalse(r.equal);
            testCase.verifyTrue(any(contains(r.differences, 'coef[')));
        end

        function diffModelsGrRuleIsOrderInsensitive(testCase)
            % The improvement over a string compare: "a and b" == "b and a".
            withGpr = find(cellfun(@(r) contains(r,' and '), testCase.model.grRules), 1);
            testCase.assumeNotEmpty(withGpr, 'model has an AND grRule');
            modelB = testCase.model;
            genes = strtrim(strsplit(modelB.grRules{withGpr}, ' and '));
            modelB.grRules{withGpr} = strjoin(fliplr(genes), ' and ');
            r = diffModels(testCase.model, modelB);
            % this reaction must not be reported as a grRule difference
            testCase.verifyFalse(any(contains(r.differences, ...
                [testCase.model.rxns{withGpr} ': grRule'])));
        end

        function diffModelsGrRuleLogicalChangeIsDetected(testCase)
            withGpr = find(cellfun(@(r) contains(r,' and '), testCase.model.grRules), 1);
            testCase.assumeNotEmpty(withGpr, 'model has an AND grRule');
            modelB = testCase.model;
            modelB.grRules{withGpr} = strrep(modelB.grRules{withGpr}, ' and ', ' or ');
            r = diffModels(testCase.model, modelB);
            testCase.verifyFalse(r.equal);
            testCase.verifyTrue(any(contains(r.differences, ...
                [testCase.model.rxns{withGpr} ': grRule'])));
        end

        function diffModelsTruncatesPerCategory(testCase)
            modelB = testCase.model;
            modelB.lb = modelB.lb - 1; % a bound diff on every reaction
            r = diffModels(testCase.model, modelB, 'maxPerCategory', 5);
            testCase.verifyFalse(r.equal);
            testCase.verifyTrue(any(contains(r.differences, 'truncated at 5')));
        end


        function compareMultipleModelsAcceptsModelsWithoutOptionalField(testCase)
            [a, b] = comparisonModels();
            b.eccodes = {'1.1.1.1';'2.7.1.1';''};
            evalc('cs = compareMultipleModels({a, b});');
            testCase.verifyEqual(cs.eccodes.comparison, [false true]);
            testCase.verifyEqual(cs.eccodes.nElements, 2);
        end

        function compareMultipleModelsComparesSingleEcNumbers(testCase)
            % Two EC numbers are shared, two are in the first model only, and reactions
            % without EC number do not count.
            [a, b] = comparisonModels();
            a.eccodes = {'1.1.1.1;1.1.1.2';'2.7.1.1;2.7.1.2';''};
            b.eccodes = {'1.1.1.1';'2.7.1.1';''};
            evalc('cs = compareMultipleModels({a, b});');
            testCase.verifyEqual(cs.eccodes.comparison, logical([1 1; 1 0; 0 1]));
            testCase.verifyEqual(cs.eccodes.nElements, [2; 2; 0]);
        end

        function compareMultipleModelsListsAllCombinationsOfFewModels(testCase)
            [a, b] = comparisonModels();
            c = a; c.id = 'C'; c.rxns{1} = 'r5';
            evalc('cs = compareMultipleModels({a, b, c});');
            testCase.verifyEqual(cs.rxns.comparison, ...
                logical([1 1 1; 1 1 0; 1 0 1; 0 1 1; 1 0 0; 0 1 0; 0 0 1]));
            % r2 is in all, r1 in A and B, r3 in A and C, r4 in B and r5 in C only
            testCase.verifyEqual(cs.rxns.nElements, [1; 1; 1; 0; 0; 1; 1]);
        end

        function compareMultipleModelsListsOnlyUsedCombinationsOfManyModels(testCase)
            % 30 models have about 1e9 combinations.
            a = comparisonModels();
            models = cell(1, 30);
            for i = 1:30
                models{i} = a;
                models{i}.id = sprintf('m%d', i);
                models{i}.rxns{3} = sprintf('own%d', i);
            end
            evalc('cs = compareMultipleModels(models);');
            testCase.verifyEqual(cs.rxns.comparison, [true(1, 30); logical(eye(30))]);
            testCase.verifyEqual(cs.rxns.nElements, [2; ones(30, 1)]);
        end

        function compareMultipleModelsKeepsTheRandomState(testCase)
            old = rng;
            testCase.addTeardown(@() rng(old));
            [a, b] = comparisonModels(); %#ok<ASGLU>
            rng(1);
            before = rng;
            evalc('compareMultipleModels({a, b});');
            testCase.verifyEqual(rng, before);
        end

        function diffModelsGrRuleLogicIgnoresRedundantIsozymes(testCase)
            [a, ~] = comparisonModels();
            b = a;
            a.grRules = {'(G1 and G2) or (G2 and G1)'; '(G1 or G2) and (G1 or G3)'; 'G1'};
            b.grRules = {'G1 and G2'; 'G1 or (G2 and G3)'; 'G1 or (G1 and G2)'};
            r = diffModels(a, b);
            testCase.verifyTrue(r.equal, strjoin(r.differences, newline));
            b.grRules{3} = 'G1 or G2';
            r = diffModels(a, b);
            testCase.verifyEqual(numel(r.differences), 1);
        end

        function diffModelsShowsSmallDifferences(testCase)
            [a, ~] = comparisonModels();
            a.S(1, 1) = -59.27644;
            b = a;
            b.S(1, 1) = -59.27636;
            r = diffModels(a, b);
            testCase.verifyTrue(contains(r.differences{1}, 'A=-59.27644 B=-59.27636'));
        end
    end
end

function [a, b] = comparisonModels()
% Two linear models of three reactions, of which the last has another id.
a = struct();
a.id = 'A';
a.rxns = {'r1';'r2';'r3'}; a.rxnNames = a.rxns;
a.mets = {'m1';'m2';'m3'}; a.metNames = a.mets; a.metComps = ones(3,1);
a.comps = {'c'}; a.compNames = {'cytosol'};
a.S = sparse([-1 0 0; 1 -1 0; 0 1 -1]);
a.lb = zeros(3,1); a.ub = 1000*ones(3,1); a.rev = zeros(3,1); a.c = zeros(3,1); a.b = zeros(3,1);
a.genes = {'G1';'G2';'G3'}; a.grRules = {'G1';'';''}; a.rxnGeneMat = sparse([1 0 0; 0 0 0; 0 0 0]);
b = a;
b.id = 'B';
b.rxns{3} = 'r4';
end
