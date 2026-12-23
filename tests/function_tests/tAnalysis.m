classdef tAnalysis < RavenTestCase
% tAnalysis  Tests for the flux-analysis and simulation functions in analysis/.

    methods (Test)

        function getAllowedBoundsSizes(testCase)
            [mn, mx] = getAllowedBounds(testCase.model, 1:10);
            testCase.verifyNumElements(mn, 10);
            testCase.verifyNumElements(mx, 10);
            testCase.verifyTrue(all(mx >= mn - 1e-9));
        end

        function getEssentialRxnsReturnsList(testCase)
            evalc('[ess, idx] = getEssentialRxns(testCase.model);');
            testCase.verifyClass(ess, 'cell');
            testCase.verifyTrue(all(ismember(ess, testCase.model.rxns)));
        end

        function haveFluxReturnsLogical(testCase)
            I = haveFlux(testCase.model);
            testCase.verifyNumElements(I, numel(testCase.model.rxns));
        end

        function haveFluxSeedIsReproducible(testCase)
            % The order reactions are tested in is randomised; a given
            % seed must make that order (and so results) reproducible.
            I1 = haveFlux(testCase.model, 'seed', 42);
            I2 = haveFlux(testCase.model, 'seed', 42);
            testCase.verifyEqual(I1, I2);
        end

        function haveFluxAllDeadEnds(testCase)
            % A model in which every reaction is a dead end has nothing
            % left to solve after simplification; all reactions are
            % blocked and no solver error is raised.
            m = struct();
            m.id = 'deadEnds'; m.rxns = {}; m.S = []; m.rev = [];
            m.mets = {'A';'B';'C'}; m.metNames = m.mets;
            m.comps = {'c'}; m.compNames = m.comps; m.metComps = [1;1;1];
            m.genes = {}; m.grRules = {}; m.rxnGeneMat = [];
            r = struct();
            r.rxns = {'R1';'R2'};
            r.equations = {'A[c] => B[c]';'B[c] => C[c]'};
            evalc('m = addRxns(m, r, 3);');
            m.lb = [0;0]; m.ub = [1000;1000];
            m.c = [0;0]; m.b = zeros(3,1);
            I = haveFlux(m);
            testCase.verifyEqual(I, [false; false]);
        end

        function getMinNrFluxesReturnsFlux(testCase)
            testCase.assumeMILPSolver();
            evalc('[x, I, exitFlag] = getMinNrFluxes(testCase.model, testCase.model.rxns);');
            testCase.verifyNotEmpty(x);
            %A problem this small is solved well within the time limit
            testCase.verifyEqual(exitFlag, 1);
        end

        function getMinNrFluxesFormulationsAgree(testCase)
            % The two formulations build different MILPs for the same
            % problem, so they may pick different reactions, but both
            % minimise the same objective and must therefore pick the same
            % number of them.
            testCase.assumeMILPSolver();
            evalc('[xIrrev, Iirrev, flagIrrev] = getMinNrFluxes(testCase.model, testCase.model.rxns, [], [], ''irrev'');');
            evalc('[xRev, Irev, flagRev] = getMinNrFluxes(testCase.model, testCase.model.rxns, [], [], ''reversible'');');
            testCase.verifyEqual(flagIrrev, 1);
            testCase.verifyEqual(flagRev, 1);
            testCase.verifyNumElements(xRev, numel(testCase.model.rxns));
            testCase.verifyNumElements(Irev, numel(testCase.model.rxns));
            testCase.verifyEqual(sum(Irev), sum(Iirrev));
        end

        function getMinNrFluxesResolveTiesIsDeterministic(testCase)
            % The reversible-formulation MILP is degenerate on a real model
            % (see getMinNrFluxesFormulationsAgree above): resolveTies pins
            % it to a canonical answer instead of leaving the choice to the
            % solver/seed, so three independent runs must all agree
            % (raven-gecko-parity#104).
            testCase.assumeMILPSolver();
            evalc(['[~, I1, flag1] = getMinNrFluxes(testCase.model, testCase.model.rxns, ' ...
                '[], [], ''reversible'', false, ''resolveTies'', true);']);
            evalc(['[~, I2, flag2] = getMinNrFluxes(testCase.model, testCase.model.rxns, ' ...
                '[], [], ''reversible'', false, ''resolveTies'', true);']);
            evalc(['[~, I3, flag3] = getMinNrFluxes(testCase.model, testCase.model.rxns, ' ...
                '[], [], ''reversible'', false, ''resolveTies'', true);']);
            testCase.verifyEqual(flag1, 1);
            testCase.verifyEqual(flag2, 1);
            testCase.verifyEqual(flag3, 1);
            testCase.verifyEqual(I1, I2);
            testCase.verifyEqual(I2, I3);
        end

        function getMinNrFluxesResolveTiesOnlySupportsReversible(testCase)
            testCase.verifyError( ...
                @() getMinNrFluxes(testCase.model, testCase.model.rxns, [], [], 'irrev', ...
                    false, 'resolveTies', true), ...
                'RAVEN:badInput');
        end

        function getMinNrFluxesRejectsUnknownFormulation(testCase)
            testCase.verifyError( ...
                @() getMinNrFluxes(testCase.model, testCase.model.rxns, [], [], 'both'), ...
                'RAVEN:badInput');
        end

        function getAllSubGraphsReturnsResult(testCase)
            sg = getAllSubGraphs(testCase.model);
            testCase.verifyNotEmpty(sg);
        end

        function findGeneDeletionsRuns(testCase)
            evalc('[genes, fluxes] = findGeneDeletions(testCase.model, ''sgd'');');
            testCase.verifyNotEmpty(genes);
        end

        function findGeneDeletionsComputesGrRatio(testCase)
            evalc(['[genes, ~, ~, ~, grRatioMuts] = findGeneDeletions(testCase.model, ' ...
                '''sgd'');']);
            testCase.verifyNotEmpty(genes);
            testCase.verifyEqual(numel(grRatioMuts), numel(genes));
            testCase.verifyGreaterThan(max(grRatioMuts), 0);
        end

        function findGeneDeletionsDoubleDeletionSizes(testCase)
            % Three genes with solvable single deletions give three gene pairs.
            m = struct();
            m.id = 'toy'; m.name = 'toy';
            m.rxns = {'EX_a'; 'R1'; 'R2'; 'R3'; 'BIO'; 'EX_p'}; m.rxnNames = m.rxns;
            m.mets = {'a'; 'b'; 'p'}; m.metNames = m.mets; m.metComps = ones(3,1);
            m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([1 -1 -1 -1 0 0; 0 1 1 0 -1 0; 0 0 0 1 0 -1]);
            m.lb = zeros(6,1); m.ub = [10; 1000; 1000; 1000; 1000; 1000];
            m.rev = zeros(6,1); m.c = [0; 0; 0; 0; 1; 0]; m.b = zeros(3,1);
            m.genes = {'g1'; 'g2'; 'g3'}; m.grRules = {''; 'g1'; 'g2'; 'g3'; ''; ''};
            m.rxnGeneMat = sparse([0 0 0; 1 0 0; 0 1 0; 0 0 1; 0 0 0; 0 0 0]);
            evalc('[genes, fluxes, ~, ~, grRatioMuts] = findGeneDeletions(m, ''dgd'');');
            testCase.verifySize(genes, [3 2]);
            testCase.verifySize(fluxes, [numel(m.rxns) 3]);
            testCase.verifySize(grRatioMuts, [1 3]);
        end

        function traceFluxPathReturnsCells(testCase)
            testCase.assumeSolver('solveLP');
            sol = solveLP(testCase.model);
            % Use two reactions that must be metabolically connected
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            [~, exchIdx] = getExchangeRxns(testCase.model);
            % Pick an exchange reaction with non-zero flux
            exchFlux = sol.x(exchIdx);
            active   = exchIdx(abs(exchFlux) > 1e-8);
            if isempty(active), testCase.assumeTrue(false); end
            targetRxn = testCase.model.rxns{active(1)};
            evalc('[p, m, f] = traceFluxPath(testCase.model, sol.x, biomassRxn, targetRxn, ''verbose'', false);');
            % Either a path is found (cell + double) or not — both are valid
            testCase.verifyClass(f, 'double');
            testCase.verifyGreaterThanOrEqual(f, 0);
            testCase.verifyLessThanOrEqual(f, 1);
        end

        function traceFluxPathSameReactionIsIdentity(testCase)
            testCase.assumeSolver('solveLP');
            sol  = solveLP(testCase.model);
            rxn1 = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            [p, m, f] = traceFluxPath(testCase.model, sol.x, rxn1, rxn1, 'verbose', false);
            testCase.verifyEqual(f, 1.0);
            testCase.verifyNumElements(p, 1);
            testCase.verifyEmpty(m);
        end

        function walkFluxesRefusesNonInteractive(testCase)
            % The test suite itself runs under -batch, so this exercises the
            % real guard rather than a mocked one.
            testCase.assumeTrue(batchStartupOptionUsed, ...
                'Test runner is not using -batch; the non-interactive guard cannot be exercised here.');
            testCase.assumeSolver('solveLP');
            sol = solveLP(testCase.model);
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            testCase.verifyError(@() walkFluxes(testCase.model, sol.x, biomassRxn), ...
                'walkFluxes:nonInteractive');
        end

        function compareFluxesReturnsResult(testCase)
            testCase.assumeSolver('solveLP');
            solA = solveLP(testCase.model);
            o2exch = find(strcmp(testCase.model.rxnNames, 'O2 exchange'), 1);
            modelAna = setParam(testCase.model, 'eq', testCase.model.rxns(o2exch), 0);
            solB = solveLP(modelAna);
            result = compareFluxes(testCase.model, solA.x, solB.x, 'verbose', false);
            testCase.verifyTrue(isfield(result, 'turnedOn'));
            testCase.verifyTrue(isfield(result, 'turnedOff'));
            testCase.verifyTrue(isfield(result, 'flipped'));
            testCase.verifyTrue(isfield(result, 'changed'));
            testCase.verifyClass(result.changed.rxn, 'cell');
            testCase.verifyNotEmpty(result.changed.rxn);
            testCase.verifyEqual(numel(result.changed.flux1), numel(result.changed.rxn));
            testCase.verifyEqual(numel(result.changed.absDelta), numel(result.changed.rxn));
            % sorted descending
            testCase.verifyTrue(all(diff(result.changed.absDelta) <= 0));
        end

        function compareFluxesIdenticalIsEmpty(testCase)
            testCase.assumeSolver('solveLP');
            sol = solveLP(testCase.model);
            result = compareFluxes(testCase.model, sol.x, sol.x, 'verbose', false);
            testCase.verifyEmpty(result.changed.rxn);
            testCase.verifyEmpty(result.turnedOn);
            testCase.verifyEmpty(result.turnedOff);
        end

        function compareFluxesMetaboliteListRestrictsResult(testCase)
            testCase.assumeSolver('solveLP');
            solA = solveLP(testCase.model);
            o2exch = find(strcmp(testCase.model.rxnNames, 'O2 exchange'), 1);
            modelAna = setParam(testCase.model, 'eq', testCase.model.rxns(o2exch), 0);
            solB = solveLP(modelAna);
            unfiltered = compareFluxes(testCase.model, solA.x, solB.x, 'verbose', false);
            testCase.assumeNotEmpty(unfiltered.changed.rxn);

            % Name a metabolite of the largest-changing reaction, so the
            % filtered result is guaranteed to be non-empty and the subset
            % checks below are not satisfied vacuously.
            topRxn = strcmp(testCase.model.rxns, unfiltered.changed.rxn{1});
            met = testCase.model.metNames{find(testCase.model.S(:,topRxn) ~= 0, 1)};
            filtered = compareFluxes(testCase.model, solA.x, solB.x, ...
                'metaboliteList', {met}, 'verbose', false);
            testCase.verifyNotEmpty(filtered.changed.rxn);

            % Every kept reaction must involve the named metabolite, and the
            % filtered result can only be a subset of the unfiltered one.
            metIdx = strcmpi(met, testCase.model.metNames);
            withMet = testCase.model.rxns(any(testCase.model.S(metIdx,:) ~= 0, 1));
            testCase.verifyTrue(all(ismember(filtered.changed.rxn, withMet)));
            testCase.verifyTrue(all(ismember(filtered.changed.rxn, unfiltered.changed.rxn)));
        end

        function compareFluxesUnknownMetaboliteWarns(testCase)
            testCase.assumeSolver('solveLP');
            sol = solveLP(testCase.model);
            testCase.verifyWarning(@() compareFluxes(testCase.model, sol.x, sol.x, ...
                'metaboliteList', {'no such metabolite'}, 'verbose', false), ...
                'RAVEN:warning');
        end

        function getFluxZZeroVarianceSignMatchesGeneralCase(testCase)
            % The zero-variance branch's sign must agree with the general
            % branch: positive when flux increased from A to B, negative
            % when it decreased.
            solA = [1 1 1; 5 5 5];    % rxn1 constant at 1, rxn2 constant at 5
            solB = [5 5 5; 1 1 1];    % rxn1 increased to 5, rxn2 decreased to 1
            Z = getFluxZ(solA, solB);
            testCase.verifyEqual(Z(1), 100);
            testCase.verifyEqual(Z(2), -100);
        end

        function getFluxZComputesScores(testCase)
            n = numel(testCase.model.rxns);
            Z = getFluxZ(rand(n, 20), rand(n, 20));
            testCase.verifyNumElements(Z, n);
        end

        function analyzeSamplingRuns(testCase)
            n = numel(testCase.model.rxns);
            Tex = randn(n, 1);           % per-reaction expression t-scores
            solutionsA = rand(n, 20);
            solutionsB = rand(n, 20);
            evalc('scores = analyzeSampling(Tex, 18, solutionsA, solutionsB, false);');
            testCase.verifySize(scores, [n 3]);
        end

        function randomSamplingRuns(testCase)
            evalc('sols = randomSampling(testCase.model, 5, ''method'', ''achr'');');
            testCase.verifyEqual(size(sols, 1), numel(testCase.model.rxns));
        end

        function randomSamplingDeterministicWithSeed(testCase)
            % goodRxns reuse is specific to the random-objective method.
            evalc('[~, gR] = randomSampling(testCase.model, 0, ''method'', ''randomObjective'', ''runParallel'', false);');
            evalc('s1 = randomSampling(testCase.model, 5, ''method'', ''randomObjective'', ''seed'', 42, ''runParallel'', false, ''goodRxns'', gR);');
            evalc('s2 = randomSampling(testCase.model, 5, ''method'', ''randomObjective'', ''seed'', 42, ''runParallel'', false, ''goodRxns'', gR);');
            testCase.verifyEqual(s1, s2);
        end

        function reporterMetabolitesRuns(testCase)
            pvals = rand(numel(testCase.model.genes), 1);
            rm = reporterMetabolites(testCase.model, testCase.model.genes, pvals);
            testCase.verifyClass(rm, 'struct');
        end

        function reporterMetabolitesKeepsPercentInMetNames(testCase)
            % A metNames entry containing "%" must survive intact in the
            % outputFile report, not be truncated by fprintf misreading it
            % as a format directive.
            m = testCase.model;
            m.metNames{1} = 'metabolite 30% pure';
            pvals = rand(numel(m.genes), 1);
            outFile = [tempname '.txt'];
            c = onCleanup(@() delete(outFile));
            evalc('reporterMetabolites(m, m.genes, pvals, ''outputFile'', outFile);');
            content = fileread(outFile);
            testCase.verifySubstring(content, 'metabolite 30% pure');
        end

        function reporterMetabolitesIsDeterministic(testCase)
            % Closed-form background correction (RM1) must produce identical
            % Z-scores on repeated calls with identical inputs.
            pvals = rand(numel(testCase.model.genes), 1);
            rm1 = reporterMetabolites(testCase.model, testCase.model.genes, pvals);
            rm2 = reporterMetabolites(testCase.model, testCase.model.genes, pvals);
            testCase.verifyEqual(rm1.metZScores, rm2.metZScores);
        end

        function reporterMetabolitesUsesPopulationStd(testCase)
            % The closed-form background assumes genes drawn with
            % replacement from the scored pool, so it divides by the
            % population standard deviation of the gene Z-scores.
            m = struct();
            m.mets       = {'A';'B'};
            m.metNames   = {'A';'B'};
            m.genes      = {'g1';'g2';'g3'};
            m.S          = sparse([1 0; 0 1]);
            m.rxnGeneMat = sparse([1 1 0; 0 0 1]);
            pvals = [0.01; 0.2; 0.5];
            z = sqrt(2)*erfcinv(2*pvals);
            expectedA = ((z(1)+z(2))/sqrt(2) - sqrt(2)*mean(z)) / std(z,1);
            rm = reporterMetabolites(m, m.genes, pvals);
            testCase.verifyEqual(rm.metZScores(strcmp(rm.mets,'A')), expectedA, 'AbsTol', 1e-12);
            testCase.verifyEqual(rm.metPValues(strcmp(rm.mets,'A')), 0.5*erfc(expectedA/sqrt(2)), 'AbsTol', 1e-12);
        end

        function reporterMetabolitesGivesZeroScoreWhenBackgroundStdIsZero(testCase)
            % All scored genes have the same Z-score, so the background
            % standard deviation is 0 and no metabolite stands out.
            m = struct();
            m.mets       = {'A';'B'};
            m.metNames   = {'A';'B'};
            m.genes      = {'g1';'g2';'g3'};
            m.S          = sparse([1 0; 0 1]);
            m.rxnGeneMat = sparse([1 1 0; 0 0 1]);
            rm = reporterMetabolites(m, m.genes, [0.2; 0.2; 0.2]);
            testCase.verifyEqual(rm.metZScores, zeros(2,1));
            testCase.verifyEqual(rm.metPValues, 0.5*ones(2,1));
        end

        function reporterMetabolitesGivesZeroScoreForRoundedIdenticalZScores(testCase)
            % The mean of identical Z-scores can differ from them by
            % rounding, which must not read as a background spread. These
            % gene counts leave a rounding residual.
            for n = [7 8 15 20000]
                m = struct();
                m.mets       = {'A'};
                m.metNames   = {'A'};
                m.genes      = arrayfun(@(i) sprintf('g%d',i), 1:n, 'UniformOutput', false)';
                m.S          = sparse(1);
                m.rxnGeneMat = sparse(ones(1, n));
                for pv = [0.2 0.37]
                    rm = reporterMetabolites(m, m.genes, pv*ones(n,1));
                    testCase.verifyEqual(rm.metZScores, 0);
                    testCase.verifyEqual(rm.metPValues, 0.5);
                end
            end
        end

        function reporterMetabolitesKeepsTinyRealSpreadOfZScores(testCase)
            % A spread far above rounding is a background: three genes
            % whose Z-scores differ by 1e-10 are scored against it.
            m = struct();
            m.mets       = {'A'};
            m.metNames   = {'A'};
            m.genes      = {'g1';'g2';'g3'};
            m.S          = sparse(1);
            m.rxnGeneMat = sparse([1 1 0]);
            z = 1e-10*[1;2;3];
            pvals = 0.5*erfc(z/sqrt(2));
            rm = reporterMetabolites(m, m.genes, pvals);
            zz = sqrt(2)*erfcinv(2*pvals);
            expected = ((zz(1)+zz(2))/sqrt(2) - sqrt(2)*mean(zz)) / std(zz,1);
            testCase.verifyEqual(rm.metZScores, expected, 'RelTol', 1e-6);
        end

        function reporterMetabolitesKeepsPrecisionOfCloseZScores(testCase)
            % 20000 genes with the same p-value except one that is 1000
            % ulps lower: the Z-scores differ by about 1e-13, so the scores
            % need the shifted moments. A has 10 of the identical genes,
            % B has the shifted gene.
            n = 20000;
            pv = 0.37*ones(n,1);
            pv(n) = 0.37 - 1000*eps(0.37);
            z = sqrt(2)*erfcinv(2*pv);
            m = struct();
            m.mets       = {'A';'B'};
            m.metNames   = {'A';'B'};
            m.genes      = arrayfun(@(i) sprintf('g%d',i), 1:n, 'UniformOutput', false)';
            m.S          = sparse([1 0; 0 1]);
            G = zeros(2,n); G(1,1:10) = 1; G(2,n) = 1;
            m.rxnGeneMat = sparse(G);
            rm = reporterMetabolites(m, m.genes, pv);
            [~,ia] = ismember({'A','B'}, rm.mets);
            sgn = sign(z(n)-z(1));
            testCase.verifyEqual(rm.metZScores(ia(1)), -sgn*sqrt(10/(n-1)), 'RelTol', 1e-3);
            expectedB = sgn*sqrt(n-1);
            testCase.verifyEqual(rm.metZScores(ia(2)), expectedB, 'RelTol', 1e-3);
        end

        function reporterMetabolitesKeepsPrecisionWithOutlierFirst(testCase)
            % The first gene has a Z-score of about 37 and the other 19999
            % genes differ from each other by about 1e-13 (the last one has a
            % p-value 1000 ulps lower). Moments taken relative to the first
            % gene's Z-score are off by about 5e-10 (relative); moments
            % relative to the mean are within 1e-13. The reference shifts by
            % the second gene's Z-score.
            n = 20000;
            pv = 0.37*ones(n,1);
            pv(1) = 1e-300;
            pv(n) = 0.37 - 1000*eps(0.37);
            z = sqrt(2)*erfcinv(2*pv);
            m = struct();
            m.mets       = {'A';'B'};
            m.metNames   = {'A';'B'};
            m.genes      = arrayfun(@(i) sprintf('g%d',i), 1:n, 'UniformOutput', false)';
            m.S          = sparse([1 0; 0 1]);
            G = zeros(2,n); G(1,2:11) = 1; G(2,n) = 1;
            m.rxnGeneMat = sparse(G);
            rm = reporterMetabolites(m, m.genes, pv);
            [~,ia] = ismember({'A','B'}, rm.mets);
            zr = z - z(2);
            mu = mean(zr);
            sigma = std(zr,1);
            expectedA = (sum(zr(2:11))/sqrt(10) - sqrt(10)*mu)/sigma;
            expectedB = (zr(n) - mu)/sigma;
            testCase.verifyEqual(rm.metZScores(ia(1)), expectedA, 'RelTol', 1e-11);
            testCase.verifyEqual(rm.metZScores(ia(2)), expectedB, 'RelTol', 1e-11);
        end

        function reporterMetabolitesRefusesPValuesOutsideZeroOne(testCase)
            % Three metabolites around the gene sets {1,2}, {3,4} and {5,6}.
            m = struct();
            m.mets       = {'A';'B';'C'};
            m.metNames   = {'A';'B';'C'};
            m.genes      = {'g1';'g2';'g3';'g4';'g5';'g6'};
            m.S          = sparse(eye(3));
            m.rxnGeneMat = sparse([1 1 0 0 0 0; 0 0 1 1 0 0; 0 0 0 0 1 1]);
            bad = {[0.2 0.4 0.7 0.3 0.1 1+eps], ...
                   [Inf 0.2 0.4 0.7 -Inf 0.1], ...
                   [0.2 0.4 0.7 0.3 0.1 -eps], ...
                   [0.2 0.4 0.7 0.3 0.1 -Inf]};
            for i = 1:numel(bad)
                testCase.verifyError(@() reporterMetabolites(m, m.genes, bad{i}'), 'RAVEN:badInput');
            end
            % The message gives the number of values and the first one.
            try
                reporterMetabolites(m, m.genes, [0.2 1.5 0.7 0.3 -0.1 0.1]');
                testCase.verifyFail('No error for P-values outside [0,1]');
            catch ME
                testCase.verifyEqual(ME.identifier, 'RAVEN:badInput');
                testCase.verifySubstring(ME.message, '2 of them');
                testCase.verifySubstring(ME.message, '1.5 (gene g2)');
            end
            % A value that is outside the range is refused also for a gene
            % that is not in the model.
            testCase.verifyError(@() reporterMetabolites(m, [m.genes; {'gX'}], [0.2 0.4 0.7 0.3 0.1 0.5 2]'), 'RAVEN:badInput');
            % 0 and 1 are valid, NaN is ignored
            rm = reporterMetabolites(m, m.genes, [0 0.4 0.7 0.3 NaN 1]');
            testCase.verifyEqual(numel(rm.mets), 3);
            testCase.verifyEqual(rm.metNGenes(strcmp(rm.mets,'C')), 1);
        end

        function reporterMetabolitesFieldsStayAlignedWithoutScoredGenes(testCase)
            % Metabolite C has no scored gene. All result fields drop it
            % together, so that they stay aligned with the metabolites.
            m = struct();
            m.mets       = {'A';'B';'C'};
            m.metNames   = {'A';'B';'C'};
            m.genes      = {'g1';'g2';'g3';'g4'};
            m.S          = sparse(eye(3));
            m.rxnGeneMat = sparse([1 1 0 0; 0 0 1 0; 0 0 0 0]);
            rm = reporterMetabolites(m, m.genes, [0.01; 0.2; 0.5; 0.9]);
            testCase.verifyEqual(sort(rm.mets), {'A';'B'});
            for f = {'metNames','metZScores','metPValues','metNGenes','meanZ','stdZ'}
                testCase.verifyEqual(numel(rm.(f{1})), 2, f{1});
            end
            testCase.verifyEqual(rm.metNGenes(strcmp(rm.mets,'A')), 2);
            testCase.verifyEqual(rm.metNGenes(strcmp(rm.mets,'B')), 1);
        end

        function FSEOFRuns(testCase)
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            [~, exchIdx] = getExchangeRxns(testCase.model);
            targetRxn = testCase.model.rxns{exchIdx(1)};
            outFile = [tempname '.txt'];
            evalc('targets = FSEOF(testCase.model, biomassRxn, targetRxn, 5, 0.9, outFile);');
            testCase.verifyClass(targets, 'struct');
        end

        function runRobustnessAnalysisRuns(testCase)
            [~, exchIdx] = getExchangeRxns(testCase.model);
            controlRxn = testCase.model.rxns{exchIdx(1)};
            evalc('[cFlux, oFlux] = runRobustnessAnalysis(testCase.model, controlRxn, 5);');
            testCase.verifyNumElements(cFlux, 5);
        end

        function runProductionEnvelopeRuns(testCase)
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            [~, exchIdx] = getExchangeRxns(testCase.model);
            targetRxn = testCase.model.rxns{exchIdx(1)};
            evalc('[bio, tgt] = runProductionEnvelope(testCase.model, targetRxn, biomassRxn, 5);');
            testCase.verifyNotEmpty(bio);
        end

        function runPhenotypePhasePlaneRuns(testCase)
            [~, exchIdx] = getExchangeRxns(testCase.model);
            r1 = testCase.model.rxns{exchIdx(1)};
            r2 = testCase.model.rxns{exchIdx(2)};
            evalc('g = runPhenotypePhasePlane(testCase.model, r1, r2, 3, 3);');
            testCase.verifyNotEmpty(g);
        end

        function runDynamicFBARuns(testCase)
            % Use glucose (consumed) as substrate and plot target; the function
            % always plots, so the plotted reaction must carry non-zero flux.
            [~, exchIdx] = getExchangeRxns(testCase.model);
            glcMet = find(strcmp(testCase.model.metNames, 'D-Glucose'), 1);
            glcExch = exchIdx(any(testCase.model.S(glcMet, exchIdx) ~= 0, 1));
            subRxn = testCase.model.rxns(glcExch);
            evalc(['c = runDynamicFBA(testCase.model, subRxn, 10, 0.1, 0.1, 2, ' ...
                'subRxn, {});']);
            testCase.verifyNotEmpty(c);
            % Without a reaction to plot, the figure has the biomass only
            evalc('c = runDynamicFBA(testCase.model, subRxn, 10, 0.1, 0.1, 2, {}, {});');
            testCase.verifyNotEmpty(c);
        end

        function getMinimalMediumReturnsMedium(testCase)
            testCase.assumeMILPSolver();
            evalc('[med, idx] = getMinimalMedium(testCase.model, ''verbose'', false);');
            testCase.verifyClass(med, 'cell');
            testCase.verifyClass(idx, 'double');
            % Every returned reaction must have lb < 0 (it is an uptake exchange)
            [~, exchIdx] = getExchangeRxns(testCase.model);
            testCase.verifyTrue(all(ismember(idx, exchIdx)));
            testCase.verifyTrue(all(testCase.model.lb(idx) < 0));
        end

        function getMinimalMediumExplicitGrowth(testCase)
            testCase.assumeMILPSolver();
            sol = solveLP(testCase.model);
            minG = 0.05 * sol.f;
            evalc('[med, idx] = getMinimalMedium(testCase.model, ''minGrowth'', minG, ''verbose'', false);');
            testCase.verifyClass(med, 'cell');
            testCase.verifyNotEmpty(med);
        end

        function runSimpleOptKnockRuns(testCase)
            testCase.assumeMILPSolver();
            biomassRxn = testCase.model.rxns{find(testCase.model.c == 1, 1)};
            [~, exchIdx] = getExchangeRxns(testCase.model);
            targetRxn = testCase.model.rxns{exchIdx(1)};
            evalc(['out = runSimpleOptKnock(testCase.model, targetRxn, biomassRxn, ' ...
                'testCase.model.rxns(1:5), ''rxns'', 1);']);
            testCase.verifyClass(out, 'struct');
        end


        function getAllowedBoundsAcceptsLogicalMask(testCase)
            m = analysisToy({'IN','R1','R2'}, {'A'}, [1 -1 -1], [0 0 0], [10 3 20], [0 0 0]);
            [~, mx] = getAllowedBounds(m, true(3,1), false);
            testCase.verifyEqual(mx, [10; 3; 10], 'AbsTol', 1e-6);
            [~, mx] = getAllowedBounds(m, [false; true; false], false);
            testCase.verifyEqual(mx, 3, 'AbsTol', 1e-6);
        end

        function getAllowedBoundsGivesInfForFluxWithoutLimit(testCase)
            % A <=> B by two reactions without bounds, fed by at most 10.
            m = analysisToy({'IN','R1','R2','OUT'}, {'A','B'}, [1 -1 -1 0; 0 1 1 -1], ...
                [0 -Inf -Inf 0], [10 Inf Inf Inf], [0 0 0 0]);
            for verifyEnds = [false true]
                [mn, mx] = getAllowedBounds(m, 'runParallel', false, 'verifyEnds', verifyEnds);
                testCase.verifyEqual(mn, [0; -Inf; -Inf; 0], 'AbsTol', 1e-6);
                testCase.verifyEqual(mx, [10; Inf; Inf; 10], 'AbsTol', 1e-6);
            end
        end

        function haveFluxFindsBackwardsReaction(testCase)
            % T1 only runs backwards and has rev=0. T2 is an alternative, so
            % no other reaction needs T1.
            m = analysisToy({'EX','T1','T2','BIO'}, {'S','P'}, [1 1 -1 0; 0 -1 1 -1], ...
                [0 -1000 0 0], [10 0 1000 1000], [0 0 0 1]);
            testCase.verifyTrue(all(haveFlux(m)));
            [~, deleted] = simplifyModel(m, true, false, false, false, true);
            testCase.verifyEmpty(deleted);
        end

        function haveFluxAgreesWithFluxRanges(testCase)
            % The flux ranges are the reference. Closing uptakes and some
            % reactions gives blocked reactions of all types.
            m = testCase.model;
            [~, exch] = getExchangeRxns(m);
            closed = {[], exch(1:2:end), exch, 1:7:numel(m.rxns)};
            for i = 1:numel(closed)
                m2 = m;
                m2.lb(m2.lb>0) = 0;
                m2.lb(closed{i}) = 0;
                m2.ub(closed{i}) = 0;
                [mn, mx] = getAllowedBounds(m2, [], false);
                testCase.verifyEqual(haveFlux(m2,'seed',i), mx>1e-6 | mn<-1e-6);
            end
            % net production of all metabolites allowed
            m2.b = [m2.b(:,1) inf(numel(m2.mets),1)];
            [mn, mx] = getAllowedBounds(m2, [], false);
            testCase.verifyEqual(haveFlux(m2,'seed',1), mx>1e-6 | mn<-1e-6);
        end

        function haveFluxKeepsCutOff(testCase)
            % Twelve routes, each limited to 1e-5. The last reactions of
            % the routes have wide bounds, and their sum exceeds the cut-off
            % of 2e-5, but no single one does.
            n = 12;
            id = @(s) arrayfun(@(i) sprintf('%s%d',s,i), 1:n, 'UniformOutput', false);
            m = analysisToy([{'EX'} id('R') id('D')], [{'A'} id('b')], ...
                [1 -ones(1,n) zeros(1,n); zeros(n,1) eye(n) -eye(n)], zeros(1,2*n+1), ...
                [1000 1e-5*ones(1,n) 1000*ones(1,n)], zeros(1,2*n+1));
            testCase.verifyEqual(haveFlux(m,2e-5), [true; false(2*n,1)]);
            testCase.verifyTrue(all(haveFlux(m,1e-6)));
        end

        function getMinNrFluxesReportsReactionsThatCarryFlux(testCase)
            % A backwards reaction with rev=0, and a model with ids that
            % end with _REV.
            testCase.assumeMILPSolver();
            m = analysisToy({'EX_s','BIO'}, {'S'}, [-1 -1], [-1000 10], [0 10], [0 0]);
            for formulation = {'irrev','reversible'}
                [x, I] = getMinNrFluxes(m, m.rxns, 'formulation', formulation{1});
                testCase.verifyEqual(x, [-10; 10], 'AbsTol', 1e-6);
                testCase.verifyEqual(logical(I(:)), [true; true]);
            end
            m = analysisToy({'UP','R1','R1_REV','BIO'}, {'S','P'}, [0 -1 1 -1; 1 1 -1 0], ...
                [0 0 0 5], [10 1000 1000 10], [0 0 0 0]);
            [x, I] = getMinNrFluxes(m, m.rxns);
            testCase.verifyEqual(logical(I(:)), [true; false; true; true]);
            testCase.verifyEqual(abs(x)>1e-6, logical(I(:)));
        end

        function getEssentialRxnsHandlesInfiniteBounds(testCase)
            testCase.assumeMILPSolver(); %Gurobi returns no point for an unbounded problem
            m = analysisToy({'UPT','BIO'}, {'A'}, [1 -1], [0 1], [Inf Inf], [0 0]);
            testCase.verifyEqual(getEssentialRxns(m), {'UPT'});
        end

        function runDynamicFBAConservesMass(testCase)
            % 10 glucose per unit of biomass and a growth rate of 1.
            m = analysisToy({'EX_glc','BIO','EX_x'}, {'glc','x'}, [-1 -10 0; 0 1 -1], ...
                [-10 0 0], [1000 1000 1000], [0 1 0]);
            evalc(['[conc, rxns, ~, biomass] = runDynamicFBA(m, {''EX_glc''}, 100, 0.1, 0.5, 2, ' ...
                '{''EX_glc''}, {''EX_x''});']);
            glucose = conc(strcmp(rxns,'EX_glc'),:);
            testCase.verifyEqual(biomass, 0.1*exp([0 0.5 1]), 'RelTol', 1e-6);
            testCase.verifyEqual(-diff(glucose), 10*diff(biomass), 'RelTol', 1e-4);
        end

        function getMinimalMediumKeepsTraceNutrients(testCase)
            % The uptake of the trace nutrients is below the integer
            % tolerance times the bound of 1000.
            testCase.assumeMILPSolver();
            m = analysisToy({'EX_glc','EX_mobd','EX_btn','EX_x','BIO'}, {'glc','mobd','btn','x'}, ...
                [-1 0 0 0 -10; 0 -1 0 0 -7e-6; 0 0 -1 0 -2e-6; 0 0 0 -1 0], ...
                [-10 -1000 -1000 -1000 0], 1000*ones(1,5), [0 0 0 0 1]);
            medium = getMinimalMedium(m, 'verbose', false);
            testCase.verifyEqual(sort(medium), {'EX_btn'; 'EX_glc'; 'EX_mobd'});
        end

        function getMinimalMediumChoosesBetweenTraceNutrients(testCase)
            % One of two trace nutrients is enough, so none is essential.
            testCase.assumeMILPSolver();
            m = analysisToy({'EX_glc','EX_a','EX_b','A','B','BIO'}, {'glc','a','b','t'}, ...
                [-1 0 0 0 0 -10; 0 -1 0 -1 0 0; 0 0 -1 0 -1 0; 0 0 0 1 1 -7e-6], ...
                [-10 -1000 -1000 0 0 0], 1000*ones(1,6), [0 0 0 0 0 1]);
            medium = getMinimalMedium(m, 'verbose', false);
            testCase.verifyNumElements(medium, 2);
            testCase.verifyTrue(ismember('EX_glc', medium));
        end

        function reporterMetabolitesRanksZeroPValueHighest(testCase)
            m = struct();
            m.mets = {'A';'B';'C'}; m.metNames = m.mets;
            m.genes = {'g1';'g2';'g3';'g4'}; m.S = sparse(eye(3));
            m.rxnGeneMat = sparse([1 0 0 0; 0 1 0 0; 0 0 1 1]);
            rm = reporterMetabolites(m, m.genes, [0; 1e-100; 0.2; 0.8]);
            testCase.verifyEqual(rm.mets(1:2), {'A';'B'});
        end

        function reporterMetabolitesAcceptsFoldChangesOfOneSign(testCase)
            m = struct();
            m.mets = {'A';'B'}; m.metNames = m.mets; m.genes = {'g1';'g2';'g3'};
            m.S = sparse(eye(2)); m.rxnGeneMat = sparse([1 1 0; 0 0 1]);
            outFile = string([tempname '.txt']);
            c = onCleanup(@() delete(outFile));
            rm = reporterMetabolites(m, m.genes, [0.01; 0.2; 0.5], ...
                'geneFoldChanges', [1; 2; 0.5], 'outputFile', outFile);
            testCase.verifyEqual({rm.test}, {'all','only up','only down'});
            testCase.verifyEqual(arrayfun(@(r) numel(r.mets), rm(:)'), [2 2 0]);
            testCase.verifyTrue(isfile(outFile));
        end

        function runSimpleOptKnockReportsGuaranteedProduction(testCase)
            % Without RESP the by-product C leaves by EX_P1 or by EX_P2, so
            % neither is coupled to growth until the other one is closed.
            m = analysisToy({'UPT','RESP','FERM','BIO','EX_P1','EX_P2'}, {'S','X','C'}, ...
                [1 -1 -1 0 0 0; 0 1 0.5 -1 0 0; 0 0 1 0 -1 -1], zeros(1,6), [10 1000*ones(1,5)], [0 0 0 1 0 0]);
            for target = {'EX_P1','EX_P2'}
                evalc('out = runSimpleOptKnock(m, target{1}, ''BIO'', {''RESP''});');
                testCase.verifyEmpty(out.score, target{1});
            end
            evalc('out = runSimpleOptKnock(m, ''EX_P1'', ''BIO'', {''RESP'';''EX_P2''}, ''rxns'', 2);');
            testCase.verifyEqual(out.KO, {'RESP','EX_P2'});
            testCase.verifyEqual(out.prodRate, 10, 'AbsTol', 1e-3);
        end

        function runSimpleOptKnockDoesNotDependOnOrder(testCase)
            % X and Y are equivalent single deletions, N is neutral.
            m = analysisToy({'UPT','X','Y','FERM','BIO','EX_P','N','EX_W'}, {'S','M','E','P','W'}, ...
                [1 -1 0 -1 0 0 -1 0; 0 1 -1 0 0 0 0 0; 0 0 1 0.5 -1 0 0 0; 0 0 0 1 0 -1 0 0; 0 0 0 0 0 0 1 -1], ...
                zeros(1,8), [10 1000*ones(1,7)], [0 0 0 0 1 0 0 0]);
            m.genes = {'gX';'gY';'gN'};
            m.grRules([2 3 7]) = m.genes;
            m.rxnGeneMat = sparse([2 3 7], 1:3, 1, 8, 3);
            evalc('o1 = runSimpleOptKnock(m, ''EX_P'', ''BIO'', {''X'';''Y'';''N''}, ''rxns'', 2);');
            evalc('o2 = runSimpleOptKnock(m, ''EX_P'', ''BIO'', {''N'';''Y'';''X''}, ''rxns'', 2);');
            testCase.verifyEqual(sort(o1.KO(:,2)), {'X';'Y'});
            testCase.verifyEqual(sort(o2.KO(:,2)), {'X';'Y'});
            testCase.verifyTrue(all(cellfun(@isempty,[o1.KO(:,1); o2.KO(:,1)])));
            % all genes are tested by default
            evalc('o3 = runSimpleOptKnock(m, ''EX_P'', ''BIO'', ''genesOrRxns'', ''genes'');');
            testCase.verifyEqual(sort(o3.KO), {'gX';'gY'});
        end

        function analyzeSamplingScoresReversedFluxAsOpposed(testCase)
            % The flux goes from 1 to -3 while the expression decreases.
            A = 1+0.01*[-1 1 -1 1];
            B = -3+0.01*[-1 1 -1 1];
            evalc('scores = analyzeSampling(-8, 20, A, B, true);');
            testCase.verifyEqual(scores, [0 0 1], 'AbsTol', 1e-6);
        end

        function traceFluxPathSplitsFluxOverAllConsumers(testCase)
            % PCK takes 10 % of oaa. CS, where the path starts, takes 90 %.
            m = analysisToy({'CS','L','ANA','MDH','PCK','EX'}, {'oaa','cit','mal','pep'}, ...
                [-1 0 0 1 -1 0; 1 -1 0 0 0 0; 0 1 1 -1 0 0; 0 0 0 0 1 -1], ...
                zeros(1,6), 1000*ones(1,6), zeros(1,6));
            [path, ~, fraction] = traceFluxPath(m, [90 90 10 100 10 10], 'CS', 'PCK', 'verbose', false);
            testCase.verifyEqual(path(:)', {'CS','L','MDH','PCK'});
            testCase.verifyEqual(fraction, 0.1, 'AbsTol', 1e-12);
        end

        function traceFluxPathCarbonOnlySkipsChloride(testCase)
            m = analysisToy({'R1','R2'}, {'x'}, [1 -1], [0 0], [10 10], [0 0]);
            m.metFormulas = {'Cl'};
            path = traceFluxPath(m, [1; 1], 'R1', 'R2', 'verbose', false, 'carbonOnly', true);
            testCase.verifyEmpty(path);
            m.metFormulas = {'CCl4'};
            path = traceFluxPath(m, [1; 1], 'R1', 'R2', 'verbose', false, 'carbonOnly', true);
            testCase.verifyNumElements(path, 2);
        end

        function getAllSubGraphsConnectsMetsWithOpposedSigns(testCase)
            % A and B are on opposite sides of R1 and on one side of R2.
            m = analysisToy({'R1','R2','R3'}, {'A','B','C','D'}, ...
                [-1 -1 0; 1 -1 0; 0 0 -1; 0 0 1], [0 0 0], [10 10 10], [0 0 0]);
            testCase.verifyEqual(getAllSubGraphs(m), logical([1 0; 1 0; 0 1; 0 1]));
            m = analysisToy({'IN','OUT'}, {'A'}, [1 -1], [0 0], [10 10], [0 0]);
            testCase.verifyEqual(getAllSubGraphs(m), true);
        end

        function scansAcceptObjectiveOfTwoReactions(testCase)
            % The objective value is the uptake of S.
            m = analysisToy({'EX_s','EX_o','B1','B2'}, {'S','O'}, [-1 0 -1 -1; 0 -1 -1 0], ...
                [-10 -10 0 0], 1000*ones(1,4), [0 0 1 1]);
            evalc('growth = runPhenotypePhasePlane(m, ''EX_s'', ''EX_o'', 3, 4, 4);');
            % rows are O uptake 0, 2 and 4; there is no solution with more O than S
            testCase.verifyEqual(growth, [0 2 4; 0 2 4; 0 0 4], 'AbsTol', 1e-6);
            evalc('[~, objective] = runRobustnessAnalysis(m, ''EX_s'', 3);');
            testCase.verifyEqual(objective, [10; 5; 0], 'AbsTol', 1e-6);
        end

        function findGeneDeletionsPairsOfOneOrTwoGenes(testCase)
            m = analysisToy({'EX','R1','R2','BIO'}, {'a','b'}, [1 -1 -1 0; 0 1 1 -1], ...
                [0 0 0 0], [10 1000 1000 1000], [0 0 0 1]);
            m.genes = {'g1';'g2'}; m.grRules = {'';'g1';'g2';''};
            m.rxnGeneMat = sparse([0 0; 1 0; 0 1; 0 0]);
            evalc('[genes, fluxes, ~, status, ratio] = findGeneDeletions(m, ''dgd'');');
            testCase.verifyEqual(genes, [1 2]);
            testCase.verifySize(fluxes, [4 1]);
            testCase.verifyEqual(status, [1; 1]);
            testCase.verifyEqual(ratio, 0, 'AbsTol', 1e-9);
            m.genes = {'g1'}; m.grRules = {'';'g1';'';''}; m.rxnGeneMat = sparse([0; 1; 0; 0]);
            evalc('[genes, fluxes, ~, ~, ratio] = findGeneDeletions(m, ''dgd'');');
            testCase.verifySize(genes, [0 2]);
            testCase.verifySize(fluxes, [4 0]);
            testCase.verifyEmpty(ratio);
        end

        function findGeneDeletionsAgreesWithSeparateDeletions(testCase)
            % Growth ratios and fluxes are compared with one LP per deletion.
            m = testCase.model;
            evalc('[genes, fluxes, ~, status, ratio] = findGeneDeletions(m);');
            wt = solveLP(m);
            for i = 1:numel(genes)
                m2 = removeGenes(m, m.genes(genes(i)), false, false, false);
                sol = solveLP(m2);
                if status(genes(i)) == 1
                    testCase.verifyEqual(ratio(i), sol.f/wt.f, 'AbsTol', 1e-5);
                    testCase.verifyLessThan(max(abs(m2.S*fluxes(:,i))), 1e-5);
                    testCase.verifyTrue(all(fluxes(:,i)>=m2.lb-1e-6 & fluxes(:,i)<=m2.ub+1e-6));
                else
                    testCase.verifyNotEqual(sol.stat, 1);
                end
            end
        end

        function FSEOFWorksWithoutOptionalFields(testCase)
            m = analysisToy({'IN','BIO','P'}, {'A'}, [1 -1 -1], [0 0 0], [10 1000 1000], [0 1 0]);
            m = rmfield(m, {'rxnNames','grRules'});
            evalc('targets = FSEOF(m, ''BIO'', ''P'');');
            testCase.verifyEqual(targets.amplify, [false; false; true]);
            testCase.verifyEqual(targets.knockdown, [false; true; false]);
        end
    end
end

function m = analysisToy(rxns, mets, S, lb, ub, c)
% A model without genes that has the given stoichiometry, bounds and objective
m = struct();
m.id = 'toy'; m.name = 'toy';
m.rxns = rxns(:); m.rxnNames = rxns(:); m.mets = mets(:); m.metNames = mets(:);
m.comps = {'c'}; m.compNames = {'c'}; m.metComps = ones(numel(mets),1);
m.S = sparse(S); m.lb = lb(:); m.ub = ub(:); m.c = c(:);
m.rev = double(m.lb<0 & m.ub>0); m.b = zeros(numel(mets),1);
m.genes = cell(0,1); m.grRules = repmat({''},numel(rxns),1); m.rxnGeneMat = sparse(numel(rxns),0);
end
