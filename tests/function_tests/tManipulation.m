classdef tManipulation < RavenTestCase
% tManipulation  Tests for the structural model-editing functions in manipulation/.
%
%   Assertions favour structural invariants (counts, membership, round-trips,
%   idempotence) over full golden-model comparisons, so they stay robust while
%   still exercising each function's main path. evalc is used to suppress the
%   informational printing some functions do.

    methods (Test)

        function addExchangeRxnsAddsOne(testCase)
            [m2, added] = addExchangeRxns(testCase.model, 'both', '6pgl_c');
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns) + 1);
            testCase.verifyNumElements(added, 1);
        end

        function addGenesRavenAddsGenes(testCase)
            g.genes = {'testgene1','testgene2'};
            g.geneShortNames = {'s1','s2'};
            m2 = addGenesRaven(testCase.model, g);
            testCase.verifyEqual(numel(m2.genes), numel(testCase.model.genes) + 2);
            testCase.verifyTrue(all(ismember(g.genes, m2.genes)));
        end

        function addGenesRavenPartialOverlapAddsRemainder(testCase)
            % When some genesToAdd.genes already exist in the model, the
            % others must still be added, and every parallel field must stay
            % aligned with the (trimmed) gene list.
            g.genes = {testCase.model.genes{1}; 'newgene1'};
            g.geneShortNames = {'existing','s1'};
            evalc('m2 = addGenesRaven(testCase.model, g);');
            testCase.verifyEqual(numel(m2.genes), numel(testCase.model.genes) + 1);
            testCase.verifyTrue(ismember('newgene1', m2.genes));
            testCase.verifyEqual(numel(m2.geneShortNames), numel(m2.genes));
        end

        function addMetsAddsMets(testCase)
            mta.metNames = {'newMetA','newMetB'};
            mta.compartments = {'c','e'};
            evalc('m2 = addMets(testCase.model, mta);');
            testCase.verifyEqual(numel(m2.mets), numel(testCase.model.mets) + 2);
        end

        function addRxnsAllowNewGenesKeepsGeneIdsIntact(testCase)
            % A gene id that merely contains "and"/"or" as a substring
            % (e.g. "band1") must not be shredded by the grRule parser used
            % to discover new genes.
            r.rxns = 'newRxn1';
            r.equations = '2-Oxoglutarate => TEST';
            r.grRules = 'band1 and orfeo2';
            evalc('m2 = addRxns(testCase.model, r, 2, ''c'', true, true);');
            testCase.verifyTrue(all(ismember({'band1','orfeo2'}, m2.genes)));
        end

        function addRxnsPrintsNewGeneIdWithPercent(testCase)
            % A new gene id containing "%" must not be truncated when
            % printed to the "New genes added" notice.
            r.rxns = 'newRxn1';
            r.equations = '2-Oxoglutarate => TEST';
            r.grRules = 'NEWGENE_50%_test';
            out = evalc('addRxns(testCase.model, r, 2, ''c'', true, true);');
            testCase.verifySubstring(out, 'NEWGENE_50%_test');
        end

        function addRxnsAddsRxn(testCase)
            r.rxns = 'newRxn1';
            r.equations = '2-Oxoglutarate => TEST';
            evalc('m2 = addRxns(testCase.model, r, 2, ''c'', true);');
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns) + 1);
            testCase.verifyTrue(ismember('newRxn1', m2.rxns));
        end

        function addRxnsKeepsSpontaneousAligned(testCase)
            % A model that already tracks spontaneous must keep it aligned
            % with rxns after adding reactions that don't specify it, and
            % accept an explicit spontaneous value for the new ones too.
            m = testCase.model;
            m.spontaneous = false(numel(m.rxns), 1);
            r.rxns = 'newRxn1';
            r.equations = '2-Oxoglutarate => TEST';
            evalc('m2 = addRxns(m, r, 2, ''c'', true);');
            testCase.verifyEqual(numel(m2.spontaneous), numel(m2.rxns));
            testCase.verifyFalse(m2.spontaneous(end));

            r2.rxns = 'newRxn2';
            r2.equations = '2-Oxoglutarate => TEST2';
            r2.spontaneous = true;
            evalc('m3 = addRxns(m, r2, 2, ''c'', true);');
            testCase.verifyEqual(numel(m3.spontaneous), numel(m3.rxns));
            testCase.verifyTrue(m3.spontaneous(end));
        end

        function addRxnsKeepsEquationsAligned(testCase)
            % A model that already tracks equations must keep it aligned
            % with rxns after adding a reaction, reusing the equation as
            % given rather than leaving the field short by one.
            m = testCase.model;
            m.equations = constructEquations(m);
            r.rxns = 'newRxn1';
            r.equations = '2-Oxoglutarate => TEST';
            evalc('m2 = addRxns(m, r, 2, ''c'', true);');
            testCase.verifyEqual(numel(m2.equations), numel(m2.rxns));
            testCase.verifySubstring(m2.equations{end}, 'TEST');
        end

        function addRxnsStringEqnTypeIdAlias(testCase)
            % 'id' is the string alias for eqnType=1 (match by model.mets).
            r.rxns = {'idAliasRxn'};
            r.equations = {[testCase.model.mets{1} ' => ' testCase.model.mets{2}]};
            m1 = addRxns(testCase.model, r, 1);
            m2 = addRxns(testCase.model, r, 'id');
            testCase.verifyEqual(m1.S, m2.S);
        end

        function addRxnsStringEqnTypeNameAlias(testCase)
            % 'name' is the string alias for eqnType=2 (match by model.metNames).
            r.rxns = {'nameAliasRxn'};
            r.equations = {'2-Oxoglutarate => NAMETEST'};
            evalc('m1 = addRxns(testCase.model, r, 2, ''c'', true);');
            evalc('m2 = addRxns(testCase.model, r, ''name'', ''c'', true);');
            testCase.verifyEqual(m1.S, m2.S);
        end

        function addRxnsStringEqnTypeNameCompAlias(testCase)
            % 'name[comp]' is the string alias for eqnType=3.
            r.rxns = {'namecompAliasRxn'};
            r.equations = {'2-Oxoglutarate[c] => COMPTEST[c]'};
            evalc('m1 = addRxns(testCase.model, r, 3, [], true);');
            evalc('m2 = addRxns(testCase.model, r, ''name[comp]'', [], true);');
            testCase.verifyEqual(m1.S, m2.S);
        end

        function addRxnsInvalidStringEqnTypeErrors(testCase)
            % An unrecognised string for eqnType must throw.
            r.rxns = {'errRxn'};
            r.equations = {[testCase.model.mets{1} ' => ' testCase.model.mets{2}]};
            testCase.verifyError(@() addRxns(testCase.model, r, 'invalid'), ?MException);
        end

        function addRxnsGenesMetsCopiesFromSource(testCase)
            sbmlFile = fullfile(testCase.ravenRoot,'tutorials','data','empty.xml');
            testCase.assumeDependency(exist(sbmlFile,'file')==2, 'tutorial/empty.xml');
            evalc('src = importModel(sbmlFile, [], true);');
            evalc('m2 = addRxnsGenesMets(testCase.model, src, ''r1'', true);');
            testCase.verifyTrue(ismember('r1', m2.rxns));
        end

        function addRxnsGenesMetsKeepsPercentInAlreadyPresentNotice(testCase)
            % A rxn id containing "%" that is already present in the
            % target model must survive intact in the notice, not be
            % truncated by fprintf misreading it as a format directive.
            model = testCase.model;
            model.rxns{1} = 'RXN_50%_present';
            sourceModel = model;
            r.rxns = 'newRxn1';
            r.equations = [model.mets{1} ' => ' model.mets{2}];
            evalc('sourceModel = addRxns(sourceModel, r, 1, ''c'', true);');
            out = evalc(['addRxnsGenesMets(model, sourceModel, ' ...
                '{''RXN_50%_present'',''newRxn1''});']);
            testCase.verifySubstring(out, 'RXN_50%_present');
        end

        function addTransportAddsRxn(testCase)
            evalc(['m2 = addTransport(testCase.model, ''c'', ''e'', ' ...
                '{''6-phospho-D-glucono-1,5-lactone''}, false, false, ''tr_'');']);
            testCase.verifyGreaterThan(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function addTransportOnModelWithoutAnnotationField(testCase)
            % The default LB/UB fallback must not assume model.annotation
            % exists at all, only that it may lack defaultLB/defaultUB.
            m = testCase.model;
            if isfield(m,'annotation')
                m = rmfield(m,'annotation');
            end
            evalc(['m2 = addTransport(m, ''c'', ''e'', ' ...
                '{''6-phospho-D-glucono-1,5-lactone''}, false, false, ''tr_'');']);
            testCase.verifyGreaterThan(numel(m2.rxns), numel(m.rxns));
        end

        function addTransportAcceptsRowOrientedMetNames(testCase)
            % A metNames cell array keeps whatever orientation the caller passed it in, and
            % a plain {'a','b'} literal is row-oriented. A single-metabolite
            % cell (as in addTransportAddsRxn above) cannot catch this ---
            % a 1x1 cell is the same shape whichever way you call it "row"
            % or "column" --- so this needs two or more metabolites, both
            % already present in the target compartment (the default
            % onlyToExisting=true path, which is where this crashed).
            metNames = {'CO2', 'Formate'}; %#ok<NASGU> % row-oriented on purpose
            evalc('m2 = addTransport(testCase.model, ''c'', {''e''}, ''metNames'', metNames);');
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns) + 2);
            testCase.verifyEqual(size(m2.rxnNames, 2), 1);
        end

        function addRxnsCleanEquationDoesNotWarn(testCase)
            % The "metabolite on both sides" warning must only fire for the
            % equations it names, not on every call.
            rxnsToAdd.rxns      = {'newRxn'};
            rxnsToAdd.equations = {[testCase.model.mets{1} ' => ' testCase.model.mets{2}]};
            lastwarn('');
            evalc('addRxns(testCase.model, rxnsToAdd, 1);');
            testCase.verifyEmpty(strfind(lastwarn, 'both as substrate and product')); %#ok<STRIFY>
        end

        function changeGrRulesUpdatesRule(testCase)
            m2 = changeGrRules(testCase.model, 'ACKr', 'b2296 and b1849', true);
            idx = strcmp(m2.rxns, 'ACKr');
            testCase.verifyEqual(m2.grRules{idx}, 'b2296 and b1849');
        end

        function changeRxnsUpdatesEquation(testCase)
            evalc('m2 = changeRxns(testCase.model, ''ACKr'', ''2-Oxoglutarate <=> TEST'', 2, ''c'', true);');
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function closeModelReturnsStruct(testCase)
            m2 = closeModel(testCase.model);
            testCase.verifyClass(m2, 'struct');
            testCase.verifyGreaterThanOrEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function closeModelHandlesTwoColumnBAndMetNotes(testCase)
            % b(numel(b)+1)=0 is a linear index, which for an N-by-2 b
            % (net-production bounds) does not append a row; it errors.
            % metNotes must also be padded like the other optional
            % per-metabolite fields, or it goes out of sync with mets.
            m = tManipulation.twoMetModel();  % R1: a => b
            r.rxns = {'R2'}; r.equations = {'b =>'};  % sink, so closeModel adds a boundary met
            evalc('m = addRxns(m, r, 1, [], false);');
            m.b = [zeros(2,1) ones(2,1)];     % two-column b
            m.metNotes = {'note a';'note b'};
            m2 = closeModel(m);
            testCase.verifyEqual(size(m2.b,2), 2);
            testCase.verifyEqual(size(m2.b,1), numel(m2.mets));
            testCase.verifyEqual(numel(m2.metNotes), numel(m2.mets));
        end

        function closeModelDetectsScaledAndMultiMetSinks(testCase)
            % closeModel's boundary-reaction rule is "metabolites on only
            % one side" (matching getExchangeRxns), not "coefficients
            % summing to 1 in absolute value": a scaled single-metabolite
            % sink and a multi-metabolite one must both be detected and
            % closed, while a genuine two-sided reaction is left alone.
            m = tManipulation.twoMetModel();  % R1: a => b, a genuine reaction
            r.rxns = {'R2';'R3'};
            r.equations = {'2 a =>'; '0.5 a + 0.5 b =>'};
            evalc('m = addRxns(m, r, 1, [], false);');
            nMetsBefore = numel(m.mets);
            m2 = closeModel(m);

            % Exactly R2 and R3 are exchange-like, so exactly two boundary
            % metabolites are added, one per closed reaction.
            testCase.verifyEqual(numel(m2.mets) - nMetsBefore, 2);
            testCase.verifyEqual(numel(m2.metNames), numel(m2.mets));
            testCase.verifyEqual(numel(m2.metComps), numel(m2.mets));

            idx = getIndexes(m2, {'R1';'R2';'R3'}, 'rxns');
            boundaryComp = numel(m2.comps);
            touchesBoundary = full(any(m2.S(m2.metComps==boundaryComp, idx) ~= 0, 1));
            testCase.verifyEqual(touchesBoundary, [false true true]);
        end

        function contractModelNoMoreRxns(testCase)
            evalc('m2 = contractModel(testCase.model);');
            testCase.verifyLessThanOrEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function convertToIrrevAllIrreversible(testCase)
            m2 = convertToIrrev(testCase.model);
            testCase.verifyTrue(all(m2.rev == 0));
            testCase.verifyGreaterThanOrEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function convertToIrrevSplitsBoundsAndStoichiometry(testCase)
            % A reversible reaction with bounds (-500,1000) keeps (0,1000) and
            % its stoichiometry, while the _REV copy gets (0,500) and the
            % negated stoichiometry.
            m = tManipulation.twoMetModel();
            m.rev = 1; m.lb = -500; m.ub = 1000;
            m2 = convertToIrrev(m);

            fwd = strcmp(m2.rxns, 'R1');
            rev = strcmp(m2.rxns, 'R1_REV');
            testCase.verifyTrue(any(rev));
            testCase.verifyEqual(full(m2.lb(fwd)), 0);
            testCase.verifyEqual(full(m2.ub(fwd)), 1000);
            testCase.verifyEqual(full(m2.lb(rev)), 0);
            testCase.verifyEqual(full(m2.ub(rev)), 500);
            testCase.verifyEqual(full(m2.S(:,fwd)), [-1;1]);
            testCase.verifyEqual(full(m2.S(:,rev)), [1;-1]);
        end

        function convertToIrrevReturnsNumericRev(testCase)
            m = testCase.model;
            m.rev = m.lb < 0;
            m2 = convertToIrrev(m);
            testCase.verifyClass(m2.rev, 'double');
            checkModelStruct(m2);
        end

        function convertToIrrevReverseCopyInheritsGrRule(testCase)
            % The _REV copy is catalysed by the same genes as the forward one.
            m = tManipulation.twoMetModel();
            m.rev = 1; m.lb = -500; m.ub = 1000;
            m.genes = {'g1'}; m.grRules = {'g1'}; m.rxnGeneMat = sparse(1,1,1);
            m2 = convertToIrrev(m);
            testCase.verifyEqual(m2.grRules{strcmp(m2.rxns,'R1_REV')}, 'g1');
        end

        function convertToIrrevReverseCopyInheritsSpontaneousAndPwys(testCase)
            % The _REV copy must carry the same spontaneous/pwys annotation
            % as the forward reaction, keeping both fields aligned with rxns.
            m = tManipulation.twoMetModel();
            m.rev = 1; m.lb = -500; m.ub = 1000;
            m.spontaneous = true;
            m.pwys = {'pathway1'};
            m2 = convertToIrrev(m);
            testCase.verifyEqual(numel(m2.spontaneous), numel(m2.rxns));
            testCase.verifyEqual(numel(m2.pwys), numel(m2.rxns));
            testCase.verifyTrue(m2.spontaneous(strcmp(m2.rxns,'R1_REV')));
            testCase.verifyEqual(m2.pwys{strcmp(m2.rxns,'R1_REV')}, 'pathway1');
        end

        function convertToIrrevRev2irrevPointsAtReverseCopy(testCase)
            % rev2irrev{origIdx}'s second element must be the actual
            % position of that reaction's reverse copy in irrevModel
            % (numOrigRxns+i), not just its rank among reversible
            % reactions.
            m = tManipulation.twoMetModel();       % R1: a -> b
            r.rxns = {'R2'}; r.equations = {'b <=> a'};
            evalc('m = addRxns(m, r, 1, [], false);');
            m.rev(2) = 1; m.lb(2) = -1000; m.ub(2) = 1000;
            [irrevModel, ~, rev2irrev] = convertToIrrev(m);
            pair = rev2irrev{2};
            testCase.verifyEqual(pair(1), 2);
            testCase.verifyEqual(irrevModel.rxns{pair(2)}, 'R2_REV');
        end

        function findDuplicateRxnsIgnoreDirection(testCase)
            % a -> b and b -> a are the same reaction run backwards, so they
            % group by default and stay separate when direction matters.
            m = tManipulation.twoMetModel();
            m.rxns     = {'R1';'R2'};
            m.rxnNames = {'R1';'R2'};
            m.S   = sparse([-1 1; 1 -1]);
            m.lb  = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [0;0];
            m.grRules = {'';''}; m.rxnGeneMat = sparse(2,0);

            pairs = findDuplicateRxns(m);
            testCase.verifyEqual(pairs, [1 2]);

            pairs = findDuplicateRxns(m, 'ignoreDirection', false);
            testCase.verifyEmpty(pairs);
        end

        function changeGrRulesAppendsToExistingRule(testCase)
            % replace=false must OR the new rule onto the existing one rather
            % than overwrite it, and add the new gene to the model.
            m2 = changeGrRules(testCase.model, 'ACKr', 'b9999', false);
            rule = m2.grRules{strcmp(m2.rxns, 'ACKr')};
            testCase.verifySubstring(rule, 'b9999');
            testCase.verifySubstring(rule, ' or ');
            % the gene the reaction already had must still be in the rule
            oldRule = testCase.model.grRules{strcmp(testCase.model.rxns, 'ACKr')};
            oldGene = regexp(oldRule, 'b\d+', 'match', 'once');
            testCase.verifySubstring(rule, oldGene);
            testCase.verifyTrue(ismember('b9999', m2.genes));
        end

        function copyToCompsDeleteOriginalIsAMove(testCase)
            % deleteOriginal turns the copy into a move: the reaction count is
            % unchanged and the original compartment's copy is gone.
            evalc('copied = copyToComps(testCase.model, {''p''}, ''rxns'', ''ACKr'');');
            evalc(['moved = copyToComps(testCase.model, {''p''}, ''rxns'', ''ACKr'', ' ...
                '''deleteOriginal'', true);']);
            testCase.verifyEqual(numel(copied.rxns), numel(testCase.model.rxns) + 1);
            testCase.verifyEqual(numel(moved.rxns), numel(testCase.model.rxns));
        end

        function mergeModelsMetParamDecidesUnification(testCase)
            % The same metabolite under two ids unifies when matching on names
            % and stays distinct when matching on ids.
            a = tManipulation.namedMetModel('glc_c', 'A');
            b = tManipulation.namedMetModel('glucose_c', 'B');
            evalc('byName = mergeModels({a; b});');
            evalc('byId   = mergeModels({a; b}, ''metParam'', ''mets'');');
            testCase.verifyEqual(nnz(strcmp(byName.metNames, 'Glucose')), 1);
            testCase.verifyEqual(nnz(strcmp(byId.metNames, 'Glucose')), 2);
        end

        function mergeModelsKeepsSpontaneousAligned(testCase)
            % A model carrying spontaneous merged with one that doesn't
            % must keep the field aligned with rxns, defaulting the
            % other model's reactions to false rather than leaving it
            % short.
            a = tManipulation.namedMetModel('glc_c', 'A');
            a.spontaneous = true;
            b = tManipulation.namedMetModel('glucose_c', 'B');
            evalc('merged = mergeModels({a; b}, ''metParam'', ''mets'');');
            testCase.verifyEqual(numel(merged.spontaneous), numel(merged.rxns));
            testCase.verifyTrue(merged.spontaneous(strcmp(merged.rxns,'R_A')));
            testCase.verifyFalse(merged.spontaneous(strcmp(merged.rxns,'R_B')));
        end

        function copyToCompsDefaultCompOutsideAddsCompartment(testCase)
            % Adding a new compartment without specifying compOutside must
            % not error when the model already tracks compOutside.
            m = testCase.model;
            m.compOutside = repmat({''}, numel(m.comps), 1);
            evalc('m2 = copyToComps(m, {''p''}, ''ACKr'');');
            testCase.verifyEqual(numel(m2.compOutside), numel(m2.comps));
        end

        function copyToCompsAddsCompartment(testCase)
            evalc('m2 = copyToComps(testCase.model, {''p''}, ''ACKr'');');
            testCase.verifyTrue(ismember('p', m2.comps));
            testCase.verifyGreaterThan(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function deleteUnusedGenesNoMoreGenes(testCase)
            evalc('m2 = deleteUnusedGenes(testCase.model);');
            testCase.verifyLessThanOrEqual(numel(m2.genes), numel(testCase.model.genes));
        end

        function expandModelNoFewerRxns(testCase)
            evalc('m2 = expandModel(testCase.model);');
            testCase.verifyGreaterThanOrEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function findDuplicateRxnsReturnsResult(testCase)
            pairs = findDuplicateRxns(testCase.model);
            testCase.verifyTrue(isnumeric(pairs) || islogical(pairs) || iscell(pairs));
        end

        function generateNewIdsUniqueAndPrefixed(testCase)
            ids = generateNewIds(testCase.model, 'rxns', 'r_', 5);
            testCase.verifyNumElements(ids, 5);
            testCase.verifyEqual(numel(unique(ids)), 5);
            testCase.verifyTrue(all(startsWith(ids, 'r_')));
        end

        function generateNewIdsEscapesRegexPrefix(testCase)
            % A prefix containing a regex metacharacter ('.') must be
            % matched literally: 'pX999' does not use the 'p.' prefix and
            % must not be picked up as if '.' were a wildcard.
            m.rxns = {'p.001'; 'pX999'};
            ids = generateNewIds(m, 'rxns', 'p.', 'quantity', 1);
            testCase.verifyEqual(ids{1}, 'p.002');
        end

        function generateNewIdsFollowsNumericallyLargestId(testCase)
            % 'R_9' sorts after 'R_10' as text; the next id comes from 10.
            m.rxns = {'R_9'; 'R_10'};
            ids = generateNewIds(m, 'rxns', 'R_', 'quantity', 2);
            testCase.verifyEqual(ids, {'R_11'; 'R_12'});
        end

        function generateNewIdsKeepsPaddingOfLargestId(testCase)
            m.rxns = {'R_0009'; 'R_0010'};
            ids = generateNewIds(m, 'rxns', 'R_');
            testCase.verifyEqual(ids, {'R_0011'});
        end

        function generateNewIdsIgnoresSuffixesThatAreNotIntegers(testCase)
            % Inf, fractions and overflowing numbers are not counted as
            % numbers; the next id follows the other suffixes.
            m.rxns = {'r_inf'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_001'});
            m.rxns = {'r_9.5'; 'r_3'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_4'});
            m.rxns = {'r_1e400'; 'r_0003'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_0004'});
            m.rxns = {'r_1d2'; 'r_0003'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_0004'});
            m.rxns = {'r_2.5'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_001'});
        end

        function generateNewIdsIgnoresSuffixesBeyondDoublePrecision(testCase)
            % Numbers of 2^52 or more cannot be told from fractions and
            % cannot be incremented exactly.
            m.rxns = {'r_1e300'; 'r_0003'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_0004'});
            m.rxns = {'r_9007199254740992'; 'r_0003'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_0004'});
            m.rxns = {'r_4503599627370496.5'; 'r_0003'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_0004'});
            m.rxns = {'r_4503599627370495'; 'r_0003'};
            testCase.verifyEqual(generateNewIds(m, 'rxns', 'r_'), {'r_4503599627370496'});
        end

        function mergeCompartmentsSingleComp(testCase)
            evalc('m2 = mergeCompartments(testCase.model);');
            testCase.verifyNumElements(m2.comps, 1);
        end

        function mergeCompartmentsWarnsWhenUnconstrainedMissing(testCase)
            % The warning's own text says it fires because there is no
            % unconstrained field to tell single-metabolite reactions apart
            % from real exchange reactions; the condition guarding it
            % checked the opposite, firing only when the field WAS present.
            m = testCase.model;
            testCase.verifyWarning(@() mergeCompartments(m,'deleteRxnsWithOneMet',true), ...
                'RAVEN:warning');
        end

        function mergeCompartmentsDropsStaleCompMiriams(testCase)
            % Merging collapses every compartment into one, so any
            % per-compartment MIRIAM annotation must not be left behind at the
            % original length (which would desync compMiriams from comps).
            m = testCase.model;
            m.compMiriams = cell(numel(m.comps),1);
            m.compMiriams{1}.name  = {'go'};
            m.compMiriams{1}.value = {'GO:0005737'};
            evalc('m2 = mergeCompartments(m);');
            if isfield(m2,'compMiriams')
                testCase.verifyNumElements(m2.compMiriams, numel(m2.comps));
            end
        end

        function mergeCompartmentsKeepsFirstSortedId(testCase)
            % The merged metabolite keeps the id that sorts first, not the
            % id of the copy that comes first in the model.
            m = tManipulation.mergeToyModel({'ACCOA_m';'ACCOA_c';'X_c'}, {'c';'m'}, [2;1;1]);
            evalc('m2 = mergeCompartments(m);');
            testCase.verifyEqual(sort(m2.mets), {'ACCOA_c';'X_c'});
            testCase.verifyEqual(m2.comps, {'s'});
        end

        function mergeCompartmentsPrefersCopyInMergedComp(testCase)
            % A copy that is already in compartment s keeps its id, even when
            % another copy has an id that sorts before it.
            m = tManipulation.mergeToyModel({'ACCOA_c';'ACCOA_z';'X_c'}, {'c';'s'}, [1;2;1]);
            evalc('m2 = mergeCompartments(m);');
            testCase.verifyEqual(sort(m2.mets), {'ACCOA_z';'X_c'});
        end

        function mergeModelsReturnsStruct(testCase)
            modelB = removeReactions(testCase.model, testCase.model.rxns(1:5), true, true, true);
            evalc('merged = mergeModels({testCase.model; modelB});');
            testCase.verifyClass(merged, 'struct');
            testCase.verifyNotEmpty(merged.rxns);
        end

        function mergeModelsSelfCollisionGetsUniqueIds(testCase)
            % A source model with two internally duplicate reaction ids
            % ('R1' twice) that both collide with the growing merged model
            % must each be renamed to a distinct id, not the same one.
            a = tManipulation.twoMetModel();
            b = tManipulation.duplicateRxnModel('M2');
            evalc('merged = mergeModels({a; b});');
            testCase.verifyEqual(numel(unique(merged.rxns)), numel(merged.rxns));
            newIds = merged.rxns(2:3);
            testCase.verifyTrue(all(startsWith(newIds, 'R1_M2')));
        end

        function permuteModelReversesOrder(testCase)
            n = numel(testCase.model.rxns);
            m2 = permuteModel(testCase.model, n:-1:1, 'rxns');
            testCase.verifyEqual(m2.rxns, flipud(testCase.model.rxns));
        end

        function permuteModelRemapsRxnComps(testCase)
            % After swapping compartments the rxnComps and geneComps indices
            % in the OUTPUT must follow the permutation; the input is unchanged.
            m = struct();
            m.rxns = {'r1'; 'r2'};
            m.mets = {'a_c'; 'b_e'};
            m.S    = sparse([1 -1; -1 1]);
            m.lb   = [0; 0]; m.ub = [1000; 1000]; m.rev = [0; 0];
            m.c    = [1; 0]; m.b  = [0; 0];
            m.comps     = {'c'; 'e'};
            m.compNames = {'Cytoplasm'; 'Extracellular'};
            m.metComps  = [1; 2];
            m.genes     = {'g1'; 'g2'};
            m.rxnGeneMat = sparse(eye(2));
            m.grRules   = {'g1'; 'g2'};
            m.rxnComps  = [1; 2];   % r1→comps{1}, r2→comps{2}
            m.geneComps = [1; 2];
            m2 = permuteModel(m, [2, 1], 'comps');
            % Swap: old comps{1}→new position 2, old comps{2}→new position 1
            testCase.verifyEqual(m2.rxnComps,  [2; 1]);
            testCase.verifyEqual(m2.geneComps, [2; 1]);
            % Input must be unmodified
            testCase.verifyEqual(m.rxnComps,  [1; 2]);
            testCase.verifyEqual(m.geneComps, [1; 2]);
        end

        function removeBadRxnsReturnsStruct(testCase)
            evalc('m2 = removeBadRxns(testCase.model);');
            testCase.verifyClass(m2, 'struct');
        end

        function removeBadRxnsSeedIsReproducible(testCase)
            % Which reaction is removed among several equally-valid
            % candidates is randomised; a given seed must make the choice
            % (and thus the result) reproducible across runs.
            evalc(['[~, r1] = removeBadRxns(testCase.model, ''rxnRules'', 3, ''seed'', 42);' ...
                '[~, r2] = removeBadRxns(testCase.model, ''rxnRules'', 3, ''seed'', 42);']);
            testCase.verifyEqual(r1, r2);
        end

        function removeGenesRemovesGene(testCase)
            m2 = removeGenes(testCase.model, 'b1817', true, true, false);
            testCase.verifyFalse(ismember('b1817', m2.genes));
            testCase.verifyLessThan(numel(m2.genes), numel(testCase.model.genes));
        end

        function removeMetsRemovesMet(testCase)
            m2 = removeMets(testCase.model, 'Acetate', true, true, true, true);
            testCase.verifyLessThan(numel(m2.mets), numel(testCase.model.mets));
        end

        function removeReactionsRemovesRxn(testCase)
            m2 = removeReactions(testCase.model, testCase.model.rxns(1), true, true, true);
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns) - 1);
            testCase.verifyFalse(ismember(testCase.model.rxns{1}, m2.rxns));
        end

        function replaceMetsMergesMet(testCase)
            evalc('m2 = replaceMets(testCase.model, ''Acetaldehyde'', ''Acetate'');');
            testCase.verifyLessThan(numel(m2.mets), numel(testCase.model.mets));
        end

        function replaceMetsVerboseKeepsPercentInRxnId(testCase)
            % A reaction id containing "%" that is reported by 'verbose'
            % must survive intact, not be truncated by fprintf misreading
            % it as a format directive.
            m = struct();
            m.id='t'; m.rxns={'R_50%_test';'R2'}; m.rxnNames=m.rxns;
            m.mets={'x';'y';'z'}; m.metNames=m.mets; m.metComps=[1;1;1];
            m.comps={'c'}; m.compNames={'c'};
            m.S=sparse([-1 0; 0 -1; 1 1]); % R_50%_test: x=>z   R2: y=>z
            m.lb=[0;0]; m.ub=[1000;1000]; m.rev=[0;0]; m.c=[0;0]; m.b=zeros(3,1);
            m.genes={}; m.grRules={'';''}; m.rxnGeneMat=sparse(2,0);
            out = evalc('replaceMets(m, ''x'', ''y'', ''verbose'', true);');
            testCase.verifySubstring(out, 'R_50%_test');
        end

        function replaceMetsByIdAddsRatherThanOverwrites(testCase)
            % A reaction where the replacement metabolite is already itself
            % a participant must keep that contribution: x+y=> must become
            % 2y=>, not just y=>, once x is replaced by y.
            m = struct();
            m.id='t'; m.rxns={'R1';'R2'}; m.rxnNames=m.rxns;
            m.mets={'x';'y';'z'}; m.metNames=m.mets; m.metComps=[1;1;1];
            m.comps={'c'}; m.compNames={'c'};
            m.S=sparse([0 -1; 0 -1; -1 0]); % R1: z=>   R2: x+y=>
            m.lb=[0;0]; m.ub=[1000;1000]; m.rev=[0;0]; m.c=[0;0]; m.b=zeros(3,1);
            m.genes={}; m.grRules={'';''}; m.rxnGeneMat=sparse(2,0);
            evalc('m2 = replaceMets(m, ''x'', ''y'', ''identifiers'', true);');
            yRow = strcmp(m2.mets,'y');
            r2 = strcmp(m2.rxns,'R2');
            testCase.verifyEqual(full(m2.S(yRow,r2)), -2);
        end

        function replaceMetsByNameKeepsBShapeAndRuns(testCase)
            % A model with a two-column b (net-production bounds) must
            % keep that shape after the metabolites-with-duplicate-name
            % merge, and the final contractModel call must not error from
            % a stale post-deletion metabolite index or a disabled
            % distReverse.
            m = struct();
            m.id='t'; m.rxns={'R1';'R2'}; m.rxnNames=m.rxns;
            m.mets={'ox1';'ox2';'w'}; m.metNames={'oxygen';'o2';'w'};
            m.metComps=[1;1;1]; m.comps={'c'}; m.compNames={'c'};
            m.S=sparse([-1 0; 0 -1; 1 1]); % R1: oxygen=>w   R2: o2=>w
            m.lb=[0;0]; m.ub=[1000;1000]; m.rev=[0;0]; m.c=[0;0];
            m.b=[zeros(3,1) ones(3,1)]; % two-column b
            m.genes={}; m.grRules={'';''}; m.rxnGeneMat=sparse(2,0);
            evalc('m2 = replaceMets(m, ''oxygen'', ''o2'');');
            testCase.verifyEqual(size(m2.b,2), 2);
            testCase.verifyEqual(size(m2.b,1), numel(m2.mets));
            testCase.verifyEqual(numel(m2.mets), 2); % oxygen and o2 merged
        end

        function replaceMetsByNameLeavesUnrelatedDuplicatesAlone(testCase)
            % Merging "oxygen" into "o2" makes r1 a duplicate of r2, which is
            % contracted. unrelated1 and unrelated2 are duplicates of each
            % other that do not involve either metabolite; contractModel is
            % restricted to the reactions of the merged metabolite, so they
            % must stay. (By name the replacement's row is the one deleted,
            % so the restriction has to follow the metabolite that is left.)
            m = tManipulation.duplicateModel();
            evalc('m2 = replaceMets(m, ''oxygen'', ''o2'');');
            testCase.verifyEqual(numel(m2.mets), 3);
            testCase.verifyTrue(all(ismember({'unrelated1';'unrelated2'}, m2.rxns)));
            testCase.verifyEqual(sum(ismember({'r1';'r2'}, m2.rxns)), 1);
            testCase.verifyEqual(numel(m2.rxns), 3);
        end

        function replaceMetsByIdLeavesUnrelatedDuplicatesAlone(testCase)
            m = tManipulation.duplicateModel();
            evalc('m2 = replaceMets(m, ''a'', ''b'', ''identifiers'', true);');
            testCase.verifyEqual(numel(m2.mets), 3);
            testCase.verifyTrue(all(ismember({'unrelated1';'unrelated2'}, m2.rxns)));
            testCase.verifyEqual(sum(ismember({'r1';'r2'}, m2.rxns)), 1);
        end

        function replaceMetsByNameStillContractsTheNewDuplicate(testCase)
            % The restriction must not switch the contraction off: r1 and
            % r2 become identical once the two metabolites are one.
            m = tManipulation.duplicateModel();
            evalc('m2 = replaceMets(m, ''oxygen'', ''o2'');');
            testCase.verifyLessThan(numel(m2.rxns), numel(m.rxns));
            rowO2 = find(strcmp(m2.metNames, 'o2'));
            testCase.verifyEqual(numel(rowO2), 1);
        end

        function setExchangeBoundsFindsAllMultiExchangeMets(testCase)
            % Every metabolite exchanged by more than one reaction must be
            % reported, not just whichever one happens to line up between
            % two differently-sized index ranges compared directly against
            % each other.
            m = struct();
            m.id='t';
            m.rxns={'r1';'r2';'r3';'r4';'r5';'r6';'r7'}; m.rxnNames=m.rxns;
            m.mets={'met1';'met2';'met3';'met4';'met5'};
            m.metNames={'MetOne';'MetTwo';'MetThree';'MetFour';'MetFive'};
            m.metComps=[1;1;1;1;1]; m.comps={'c'}; m.compNames={'c'};
            % r1:=>met5  r2:=>met1  r3:=>met2  r4:met5=>  r5:=>met3  r6:=>met4  r7:met3=>
            m.S = sparse(5,7);
            m.S(5,1)=1; m.S(1,2)=1; m.S(2,3)=1; m.S(5,4)=-1; m.S(3,5)=1; m.S(4,6)=1; m.S(3,7)=-1;
            m.lb=-1000*ones(7,1); m.ub=1000*ones(7,1); m.rev=ones(7,1); m.c=zeros(7,1); m.b=zeros(5,1);
            m.genes={}; m.grRules=repmat({''},7,1); m.rxnGeneMat=sparse(7,0);
            txt = evalc('setExchangeBounds(m);');
            testCase.verifySubstring(txt, 'MetThree');
            testCase.verifySubstring(txt, 'MetFive');
        end

        function setExchangeBoundsRuns(testCase)
            evalc('m2 = setExchangeBounds(testCase.model, {''ac_e'';''akg_e''}, -500, 500);');
            testCase.verifyClass(m2, 'struct');
        end

        function setParamUncOnModelWithoutAnnotationField(testCase)
            % 'unc' falls back to default LB/UB (-1000/1000) when there is
            % no annotation field at all, not just when annotation exists
            % but lacks defaultLB/defaultUB.
            m = testCase.model;
            if isfield(m,'annotation')
                m = rmfield(m,'annotation');
            end
            m2 = setParam(m, 'unc', m.rxns(1), 0);
            idx = strcmp(m2.rxns, m.rxns{1});
            testCase.verifyEqual(m2.lb(idx), -1000);
            testCase.verifyEqual(m2.ub(idx), 1000);
        end

        function setParamObjective(testCase)
            m2 = setParam(testCase.model, 'obj', testCase.model.rxns(1), 1);
            idx = strcmp(m2.rxns, testCase.model.rxns{1});
            testCase.verifyEqual(m2.c(idx), 1);
        end

        function setParamUpperBound(testCase)
            m2 = setParam(testCase.model, 'ub', testCase.model.rxns(1), 42);
            idx = strcmp(m2.rxns, testCase.model.rxns{1});
            testCase.verifyEqual(m2.ub(idx), 42);
        end

        function simplifyModelReturnsStruct(testCase)
            evalc('m2 = simplifyModel(testCase.model);');
            testCase.verifyClass(m2, 'struct');
            testCase.verifyLessThanOrEqual(numel(m2.rxns), numel(testCase.model.rxns));
        end

        function simplifyModelKeepsMetsConstrainedByB(testCase)
            % R2 is constrained to zero flux, so deleteZeroInterval removes
            % it and leaves C in no reaction at all. A non-zero b is a
            % boundary condition on C, and removing the metabolite takes
            % that row of b with it, so whatever solves the reduced model
            % is no longer asked to produce C.
            m = struct();
            m.id = 'test';
            m.rxns = {'R1';'R2'}; m.rxnNames = m.rxns;
            m.mets = {'A';'B';'C'}; m.metNames = m.mets; m.metComps = [1;1;1];
            m.comps = {'c'}; m.compNames = m.comps;
            m.S = sparse([-1 0; 1 -1; 0 1]);   % R1: A => B, R2: B => C
            m.lb = [0;0]; m.ub = [1000;0]; m.rev = [0;0]; m.c = [0;0];
            m.genes = {}; m.grRules = {'';''}; m.rxnGeneMat = sparse(2,0);
            m.b = zeros(3,2);
            m.b(3,:) = [1 1];                  % C must be produced, 1 unit

            evalc('[reduced,~,deletedMets] = simplifyModel(m,false,false,true);');
            testCase.verifyTrue(ismember('C', reduced.mets));
            testCase.verifyFalse(ismember('C', deletedMets));
            testCase.verifyEqual(reduced.b(strcmp(reduced.mets,'C'),:), [1 1]);

            % Without that constraint C is dead weight and is removed.
            m.b(3,:) = [0 0];
            evalc('reduced = simplifyModel(m,false,false,true);');
            testCase.verifyFalse(ismember('C', reduced.mets));
        end

        function sortIdentifiersSortsRxns(testCase)
            m2 = sortIdentifiers(testCase.model);
            testCase.verifyEqual(sort(m2.rxns), m2.rxns);
        end

        function sortModelPreservesCounts(testCase)
            m2 = sortModel(testCase.model);
            testCase.verifyEqual(numel(m2.rxns), numel(testCase.model.rxns));
            testCase.verifyEqual(numel(m2.mets), numel(testCase.model.mets));
        end

        function sortModelKeepsDirectionByDefault(testCase)
            % Only sortReversible=true reorients a reversible reaction; the
            % default leaves the stoichiometry as given.
            m = struct();
            m.id = 'toy'; m.rxns = {'R1'}; m.mets = {'A[c]';'B[c]'};
            m.metNames = {'A';'B'}; m.comps = {'c'}; m.metComps = [1;1];
            m.S = sparse([1;-1]); m.lb = -1000; m.ub = 1000; m.rev = 1;
            m.c = 0; m.b = [0;0]; m.genes = cell(0,1);
            m.rxnGeneMat = sparse(1,0); m.grRules = {''};
            m2 = sortModel(m);
            testCase.verifyEqual(full(m2.S), [1;-1]);
            m3 = sortModel(m, 'sortReversible', true);
            testCase.verifyEqual(full(m3.S), [-1;1]);
        end

        function sortReactionOrderSeedIsReproducible(testCase)
            % The local search proposes swaps randomly; a given seed must
            % make its result reproducible across runs.
            m = testCase.model;
            m.subSystems = repmat({{'ALL'}}, numel(m.rxns), 1);
            m1 = sortModel(m, 'sortReversible', false, 'sortReactionOrder', true, 'seed', 5);
            m2 = sortModel(m, 'sortReversible', false, 'sortReactionOrder', true, 'seed', 5);
            testCase.verifyEqual(m1.rxns, m2.rxns);
        end

        function sortReactionOrderUsesSubsystemsOwnColumns(testCase)
            % sortReactionOrder must score and reorder a subsystem's own
            % reactions, not whichever columns happen to occupy the first
            % nRxns positions of the whole model: with a chain A->B->C->D
            % split across R2 (A=>B), R3 (B=>C) and R1 (C=>D) -- placed
            % after two unrelated filler reactions so the subsystem is NOT
            % at the start of model.rxns -- the only production-before-
            % consumption order is R2, then R3, then R1.
            m = struct();
            m.id='t'; m.rxns={'FILLER1';'FILLER2';'R1';'R2';'R3'}; m.rxnNames=m.rxns;
            m.mets={'fa';'fb';'fc';'fd';'A';'B';'C';'D'}; m.metNames=m.mets;
            m.metComps=ones(8,1); m.comps={'c'}; m.compNames={'c'};
            S=zeros(8,5);
            S(1,1)=-1; S(2,1)=1;  % FILLER1: fa=>fb
            S(3,2)=-1; S(4,2)=1;  % FILLER2: fc=>fd
            S(7,3)=-1; S(8,3)=1;  % R1: C=>D
            S(5,4)=-1; S(6,4)=1;  % R2: A=>B
            S(6,5)=-1; S(7,5)=1;  % R3: B=>C
            m.S=sparse(S);
            m.lb=zeros(5,1); m.ub=ones(5,1)*1000; m.rev=zeros(5,1); m.c=zeros(5,1);
            m.b=zeros(8,1);
            m.genes={}; m.grRules=repmat({''},5,1); m.rxnGeneMat=sparse(5,0);
            m.subSystems={{};{};{'CHAIN'};{'CHAIN'};{'CHAIN'}};

            rng(1);
            m2=sortModel(m,'sortReversible',false,'sortReactionOrder',true);
            posR1=find(strcmp(m2.rxns,'R1'));
            posR2=find(strcmp(m2.rxns,'R2'));
            posR3=find(strcmp(m2.rxns,'R3'));
            testCase.verifyLessThan(posR2, posR3);
            testCase.verifyLessThan(posR3, posR1);
        end

        function standardizeGrRulesReturnsRules(testCase)
            evalc('grRules = standardizeGrRules(testCase.model);');
            testCase.verifyNumElements(grRules, numel(testCase.model.rxns));
        end

        function findPotentialErrorsFlagsOnlyNonDnf(testCase)
            m = struct();
            m.rxns = {'R1';'R2';'R3';'R4'};
            m.grRules = {'((G1 and G2) or G3)'      % DNF, just bracketed
                         '(G1 or G2) or (G3 and G4)' % DNF
                         'G1 or G2'                  % DNF
                         '(G1 or G2) and (G3 or G4)'};% genuinely non-DNF
            issues = findPotentialErrors(m);
            testCase.verifyEqual(vertcat(issues.index), 4);
        end

        function findPotentialErrorsReportsUnparseable(testCase)
            m = struct();
            m.rxns = {'R1'};
            m.grRules = {'(G1 and G2'};
            issues = findPotentialErrors(m);
            testCase.verifyNumElements(issues, 1);
            testCase.verifySubstring(issues(1).reason, 'Cannot be parsed');
        end

        function standardizeGrRulesRepairsBracketedDnf(testCase)
            % A rule that is DNF but redundantly bracketed must be repaired,
            % not skipped: standardizeGrRules leaves flagged rules alone, so a
            % false positive from findPotentialErrors silently prevents repair.
            m = struct();
            m.rxns = {'R1'};
            m.grRules = {'((G1 and G2) or G3)'};
            m.genes = {'G1';'G2';'G3'};
            m.rxnGeneMat = sparse([1 1 1]);
            [grRules,~,indexes2check] = standardizeGrRules(m, true);
            testCase.verifyEmpty(indexes2check);
            testCase.verifyEqual(grRules{1}, '(G1 and G2) or G3');
        end

        function standardizeGrRulesKeepsPercentInWarning(testCase)
            % A rxn id containing a literal "%" must survive intact in the
            % "potentially problematic relationships" warning, not be
            % truncated by sprintf/warning misreading it as a directive.
            m.rxns = {'RXN_50%_TEST'};
            m.grRules = {'(G1 or G2) and G3'};
            m.genes = {'G1';'G2';'G3'};
            m.rxnGeneMat = sparse([1 1 1]);
            lastwarn('');
            evalc('standardizeGrRules(m);');
            msg = lastwarn();
            testCase.verifySubstring(msg, 'RXN_50%_TEST');
        end

        function removeGenesMatchesWholeGeneIds(testCase)
            % Gene "10" is a prefix of "100". Removing it must not take "100"
            % with it, which an unanchored substring search would.
            m = testCase.gprTestModel('10 or 100', {'10';'100'}, [1 1]);
            r = removeGenes(m, {'10'});
            testCase.verifyEqual(r.grRules{1}, '100');
            testCase.verifyEqual(r.ub(1), 1000);
        end

        function removeGenesDropsWholeComplex(testCase)
            % A complex missing a subunit cannot form; the other isozyme lives.
            m = testCase.gprTestModel('(G1 and G2) or G3', {'G1';'G2';'G3'}, [1 1 1]);
            r = removeGenes(m, {'G1'});
            testCase.verifyEqual(r.grRules{1}, 'G3');
        end

        function removeGenesBlocksWhenNoEnzymeLeft(testCase)
            m = testCase.gprTestModel('G1 and G2', {'G1';'G2'}, [1 1]);
            r = removeGenes(m, {'G1'});
            testCase.verifyEmpty(r.grRules{1});
            testCase.verifyEqual(r.lb(1), 0);
            testCase.verifyEqual(r.ub(1), 0);
        end

        function expandModelKeepsMandatorySubunit(testCase)
            % "g1 and (g2 or g3)" is two isozymes, both needing g1. Stripping
            % brackets and splitting on ' or ' loses g1 from the second.
            m = testCase.gprTestModel('g1 and (g2 or g3)', {'g1';'g2';'g3'}, [1 1 1]);
            e = expandModel(m);
            testCase.verifyEqual(sort(e.grRules), {'g1 and g2';'g1 and g3'});
        end

        function expandModelCopiesSpontaneousAndPwys(testCase)
            % Each isozyme copy created by splitting an OR rule must inherit
            % the source reaction's spontaneous/pwys annotation, keeping both
            % fields aligned with rxns.
            m = testCase.gprTestModel('g1 or g2', {'g1';'g2'}, [1 1]);
            m.spontaneous = true;
            m.pwys = {'pathway1'};
            e = expandModel(m);
            testCase.verifyEqual(numel(e.spontaneous), numel(e.rxns));
            testCase.verifyEqual(numel(e.pwys), numel(e.rxns));
            testCase.verifyTrue(all(e.spontaneous));
            testCase.verifyTrue(all(strcmp(e.pwys, 'pathway1')));
        end

        function expandModelCopiesRxnScores(testCase)
            % Each isozyme copy created by splitting an OR rule must
            % inherit the source reaction's rxnScores, keeping it aligned
            % with rxns.
            m = testCase.gprTestModel('g1 or g2', {'g1';'g2'}, [1 1]);
            m.rxnScores = 2.5;
            e = expandModel(m);
            testCase.verifyEqual(numel(e.rxnScores), numel(e.rxns));
            testCase.verifyTrue(all(e.rxnScores == 2.5));
        end

        function expandModelDistributesBothSides(testCase)
            % Two or:s, but four isozymes.
            m = testCase.gprTestModel('(g1 or g2) and (g3 or g4)', ...
                {'g1';'g2';'g3';'g4'}, [1 1 1 1]);
            [e, rxnToCheck] = expandModel(m);
            testCase.verifyEqual(sort(e.grRules), ...
                {'g1 and g3';'g1 and g4';'g2 and g3';'g2 and g4'});
            testCase.verifyEqual(rxnToCheck, {'R1'});
        end

        function expandModelLeavesDnfAlone(testCase)
            % An OR of complexes expands without needing distributivity, so it
            % must not be reported as needing a check.
            m = testCase.gprTestModel('(g1 and g2) or (g3 and g4)', ...
                {'g1';'g2';'g3';'g4'}, [1 1 1 1]);
            [e, rxnToCheck] = expandModel(m);
            testCase.verifyEqual(sort(e.grRules), {'g1 and g2';'g3 and g4'});
            testCase.verifyEmpty(rxnToCheck);
        end


        function addFunctionsKeepAllFieldsAligned(testCase)
            % Every field of the registry must have one entry per id after
            % reactions, metabolites or genes are added.
            m = withAllFields(abModel('M'));
            r.rxns = {'N1'}; r.equations = {'A_c => X_c'}; r.grRules = {'G1 and G2'};
            evalc('added = addRxns(m, r, 1, ''c'', true, true);');
            testCase.verifyEmpty(wrongLengthFields(added));
            evalc('exchanged = addExchangeRxns(m, ''both'');');
            testCase.verifyEmpty(wrongLengthFields(exchanged));
            testCase.verifyEqual(exchanged.equations{end}, 'B[c] <=> ');
            evalc('transported = addTransport(m, ''c'', {''e''}, ''onlyToExisting'', false);');
            testCase.verifyEmpty(wrongLengthFields(transported));
            testCase.verifyEqual(transported.equations{end}, 'B[c] <=> B[e]');
            evalc('changed = changeRxns(m, ''M_R1'', ''A_c <=> 2 X_c'', 1, ''c'', true);');
            testCase.verifyEmpty(wrongLengthFields(changed));
            % what the function does not change must be the same
            testCase.verifyEqual(changed.rxnScores, m.rxnScores);
            testCase.verifyEqual(changed.spontaneous, m.spontaneous);
            testCase.verifyEqual(changed.rxnNotes, m.rxnNotes);
            testCase.verifyEqual(changed.rev, [1;0]);
            testCase.verifyEqual(full(changed.S(:,1)), [-1;0;2]);
            testCase.verifyEqual(changed.equations{1}, 'A_c <=> 2 X_c');
        end

        function mergeModelsKeepsAllFieldsAligned(testCase)
            a = withAllFields(abModel('MA'));
            b = withAllFields(abModel('MB'));
            b.mets = {'A_c';'C_c'}; b.metNames = {'A';'C'}; b.genes = {'G2'}; b.grRules = {'G2';'G2'};
            evalc('merged = mergeModels({a; b});');
            testCase.verifyEmpty(wrongLengthFields(merged));
            testCase.verifyEqual(merged.metNotes, [a.metNotes; b.metNotes(2)]);
            testCase.verifyFalse(isfield(merged, 'equations'));
            testCase.verifyEqual(merged.rxnScores, [a.rxnScores; b.rxnScores]);
            % fields that only one of the two has
            evalc('padded = mergeModels({abModel(''MA''); b});');
            testCase.verifyEmpty(wrongLengthFields(padded));
            testCase.verifyEqual(padded.metNotes(1:2), {'';''});
            testCase.verifyEqual(padded.unconstrained, [0;0;b.unconstrained(2)]);
            evalc('padded = mergeModels({b; abModel(''MA'')});');
            testCase.verifyEmpty(wrongLengthFields(padded));
            evalc('copied = copyToComps(a, {''m''});');
            testCase.verifyEmpty(wrongLengthFields(copied));
            testCase.verifyEqual(copied.equations{3}, 'A[m] => B[m]');
        end

        function mergeModelsSubSystemsHaveOneType(testCase)
            a = abModel('MA'); a.subSystems = {'S1';'S2'};
            b = abModel('MB'); b.subSystems = {'S3';'S4'};
            evalc('merged = mergeModels({a; b});');
            testCase.verifyEqual(merged.subSystems, {'S1';'S2';'S3';'S4'});
            b.subSystems = {{'S3';'S5'};{'S4'}};
            evalc('merged = mergeModels({a; b});');
            testCase.verifyEqual(merged.subSystems, {{'S1'};{'S2'};{'S3';'S5'};{'S4'}});
        end

        function mergeModelsAddsUpMetabolitesWithOneName(testCase)
            % Two ids of the second model stand for glucose[c]
            b = abModel('MB');
            b.mets = {'g1';'g2'}; b.metNames = {'glucose';'glucose'};
            b.S = sparse([-1 -1; 0 -1]);
            evalc('merged = mergeModels({abModel(''MA''); b});');
            row = strcmp(merged.metNames, 'glucose');
            testCase.verifyEqual(nnz(row), 1);
            testCase.verifyEqual(full(merged.S(row,3:4)), [-1 -2]);
        end

        function mergeModelsTranslatesCompartmentIndexes(testCase)
            a = abModel('MA'); a.rxnComps = [1;1]; a.geneComps = 1;
            b = abModel('MB'); b.comps = {'e';'c'}; b.compNames = {'extracellular';'cytosol'};
            b.rxnComps = [1;1]; b.geneComps = 1; b.genes = {'G2'}; b.grRules = {'G2';'G2'};
            evalc('merged = mergeModels({a; b});');
            testCase.verifyEqual(merged.comps(merged.rxnComps), {'c';'c';'e';'e'});
            testCase.verifyEqual(merged.comps(merged.geneComps), {'c';'e'});
        end

        function mergeModelsKeepsTheSourceIdOnASecondMerge(testCase)
            evalc('merged = mergeModels({abModel(''MA''); abModel(''MB'')});');
            evalc('merged = mergeModels({merged; abModel(''MC'')});');
            testCase.verifyEqual(merged.rxnFrom, {'MA';'MA';'MB';'MB';'MC';'MC'});
        end

        function mergeModelsRenamesMetsUntilUnique(testCase)
            % A_c and A_c_MB are taken, and the A_c of MB is another metabolite
            a = abModel('MA'); a.mets{2} = 'A_c_MB';
            b = abModel('MB'); b.metNames = {'X';'Y'};
            evalc('merged = mergeModels({a; b});');
            testCase.verifyEqual(numel(unique(merged.mets)), 4);
        end

        function mergeModelsNamesTheConflictingCompartment(testCase)
            b = abModel('MB'); b.comps = {'c2';'x'}; b.compNames = {'cytosol';'other'};
            testCase.verifyError(@() mergeModels({abModel('MA'); b}), 'RAVEN:badInput');
        end

        function modelsWithoutGenesCanBeExtended(testCase)
            noGenes = @(m) rmfield(m, {'genes','grRules','rxnGeneMat'});
            m = noGenes(abModel('MA'));
            r.rxns = {'N1'}; r.equations = {'A_c => 2 B_c'};
            added = addRxns(m, r, 1);
            testCase.verifyEqual(numel(added.rxns), 3);
            testCase.verifyFalse(isfield(added, 'genes'));
            r.grRules = {'G5'};
            evalc('added = addRxns(m, r, 1, [], false, true);');
            testCase.verifyEqual(added.genes, {'G5'});
            testCase.verifyEqual(full(added.rxnGeneMat), [0;0;1]);
            evalc('merged = mergeModels({m; noGenes(abModel(''MB''))});');
            testCase.verifyEqual(numel(merged.rxns), 4);
            evalc('merged = mergeModels({m; abModel(''MB'')});');
            testCase.verifyEqual(merged.grRules, {'';'';'G1';'G1'});
        end

        function copyToCompsKeepsStoichiometryOfTransportedMets(testCase)
            % A is in both c and e. The copy of A[c] => B[c] must consume A[m],
            % and the transport A[c] => A[e] has no net reaction within m.
            m = abModel('M');
            m.mets = {'A_c';'A_e';'B_c'}; m.metNames = {'A';'A';'B'}; m.metComps = [1;2;1]; m.b = zeros(3,1);
            m.rxns = {'T';'R'}; m.S = sparse([-1 -1; 1 0; 0 1]); m.rxnComps = [1;1];
            evalc('copied = copyToComps(m, {''m''});');
            testCase.verifyFalse(ismember('T_m', copied.rxns));
            testCase.verifyEqual(constructEquations(copied, 'R_m'), {'A[m] => B[m]'});
            testCase.verifyEqual(copied.comps{copied.rxnComps(strcmp(copied.rxns,'R_m'))}, 'm');
        end

        function copyToCompsAcceptsOneIdAsText(testCase)
            evalc('copied = copyToComps(abModel(''M''), ''er'');');
            testCase.verifyEqual(copied.comps, {'c';'e';'er'});
        end

        function addRxnsKeepsCoefficientsAndNamesAsGiven(testCase)
            % Explicit coefficients must not depend on what an equation
            % string can express: digits, and names starting with a number.
            m = abModel('M'); m.metNames = {'2 oxoglutarate';'B'};
            r.rxns = {'N1'}; r.lb = 0;
            r.mets = {'2 oxoglutarate[c]','B[c]'}; r.stoichCoeffs = [-59.3051731234567 0.00012345678];
            added = addRxns(m, r, 3);
            testCase.verifyEqual(full(added.S(:,end)), r.stoichCoeffs');
            changed = changeRxns(m, 'M_R1', struct('mets',{{'A_c','B_c'}},'stoichCoeffs',[-1/3 2/3]));
            testCase.verifyEqual(full(changed.S(:,1)), [-1/3;2/3]);
        end

        function addRxnsWarnsForAMetOnBothSidesOfCoefficients(testCase)
            r.rxns = {'N1'}; r.mets = {'A_c','A_c','B_c'}; r.stoichCoeffs = [-3 1 1];
            state = warning('off','RAVEN:warning'); cleaner = onCleanup(@() warning(state));
            lastwarn('');
            added = addRxns(abModel('M'), r, 1);
            testCase.verifySubstring(lastwarn, 'both as substrate and product');
            testCase.verifyEqual(full(added.S(:,end)), [-2;1]);
        end

        function addRxnsReadsTheDocumentedInputForms(testCase)
            m = abModel('M'); m.annotation.defaultLB = -500; m.annotation.defaultUB = 600;
            r.rxns = 'N1'; r.mets = {"A_c","B_c"}; r.stoichCoeffs = [-1 2]; %#ok<CLARRSTR>
            r.rxnComps = {'e'}; r.eccodes = ''; r.grRules = '';
            state = warning('off','RAVEN:warning'); cleaner = onCleanup(@() warning(state));
            added = addRxns(m, r, 1);
            testCase.verifyEqual(full(added.S(:,end)), [-1;2]);
            testCase.verifyEqual(added.rxnComps, [1;1;2]);
            testCase.verifyEqual([added.lb(end) added.ub(end)], [-500 600]);
        end

        function addRxnsUsesTheMetIdPrefix(testCase)
            r.rxns = {'N1'}; r.equations = {'A => newmet'};
            evalc('added = addRxns(abModel(''M''), r, 2, ''c'', ''s_'');');
            testCase.verifyEqual(added.mets{end}, 's_0001');
            r.equations = {'A_c => newmet_c'};
            evalc('added = addRxns(abModel(''M''), r, 1, ''c'', ''s_'');');
            testCase.verifyEqual(added.mets{end}, 'newmet_c');
        end

        function addRxnsAcceptsUppercaseAndLooseRules(testCase)
            r.rxns = {'N1';'N2'}; r.equations = {'A_c => 2 B_c';'A_c => 3 B_c'};
            r.grRules = {'G1 AND G2';'( G2  or G3 )'};
            evalc('added = addRxns(abModel(''M''), r, 1, [], false, true);');
            testCase.verifyEqual(added.genes, {'G1';'G2';'G3'});
            testCase.verifyEqual(added.grRules(3:4), {'G1 and G2';'G2 or G3'});
        end

        function addRxnsGenesMetsUsesTheGivenRuleAndAnnotation(testCase)
            m = abModel('M');
            src = abModel('S'); src.mets = {'akg_c';'glu_c'}; src.metNames = {'2 oxoglutarate';'glu'};
            src.S(1,1) = -1/3; src.rxnMiriams = {'mir1';'mir2'}; src.rxnReferences = {'ref1';'ref2'};
            src.genes = {'GS'}; src.geneShortNames = {'short'}; src.grRules = {'GS';'GS'};
            evalc('copied = addRxnsGenesMets(m, src, "S_R1", "addGene", "G8 or G9");');
            testCase.verifyEqual(copied.grRules{end}, 'G8 or G9');
            evalc('copied = addRxnsGenesMets(m, src, {''S_R1'',''S_R2''}, true);');
            testCase.verifyEqual(full(copied.S(:,3:4)), [0 0; 0 0; -1/3 0; 1 -1]);
            testCase.verifyEqual(copied.rxnMiriams(3:4), src.rxnMiriams);
            testCase.verifyEqual(copied.rxnReferences, {'';'';'ref1';'ref2'});
            testCase.verifyEqual(copied.geneShortNames, {'';'short'});
        end

        function addRxnsGenesMetsAndReplaceMetsWithTenComps(testCase)
            m = abModel('M');
            m.comps = [{'c'};arrayfun(@(x) sprintf('x%d',x),(2:10)','UniformOutput',false)]; m.compNames = m.comps;
            src = abModel('S'); src.comps = m.comps; src.compNames = m.comps;
            evalc('copied = addRxnsGenesMets(m, src, ''S_R1'');');
            testCase.verifyEqual(numel(copied.rxns), 3);
            evalc('replaced = replaceMets(m, ''A'', ''B'');');
            testCase.verifyEqual(numel(replaced.mets), 1);
        end

        function addMetsKeepsGivenChargeAndDeltaG(testCase)
            m = abModel('M'); m.metCharges = [NaN;-1]; m.metDeltaG = [NaN;-50];
            a.mets = {'A_e';'B_e'}; a.metNames = {'A';'B'}; a.compartments = 'e';
            a.metCharges = [-2;NaN]; a.metDeltaG = [-100;NaN];
            added = addMets(m, a);
            testCase.verifyEqual(added.metCharges(3:4), [-2;-1]);
            testCase.verifyEqual(added.metDeltaG(3:4), [-100;-50]);
        end

        function addMetsHandlesSharedMiriamAndOneColumnB(testCase)
            m = abModel('M'); m.b = [0 1;0 1];
            mir = struct('name',{{'chebi'}},'value',{{'CHEBI:1'}});
            a.mets = {'X_c';'Y_c'}; a.compartments = 'c'; a.metMiriams = {mir}; a.b = [2;3];
            added = addMets(m, a);
            testCase.verifyEqual(added.metMiriams(3:4), {mir;mir});
            testCase.verifyEqual(added.b, [0 1;0 1;2 2;3 3]);
        end

        function addTransportLeavesOutTheSourceCompartment(testCase)
            m = abModel('M');
            state = warning('off','RAVEN:warning'); cleaner = onCleanup(@() warning(state));
            evalc('[added, ids] = addTransport(m, ''c'', m.comps, ''onlyToExisting'', false);');
            testCase.verifyEqual(numel(ids), 2);
            % each transport consumes one metabolite and produces another
            testCase.verifyEqual(full(sum(added.S(:,3:4)~=0, 1)), [2 2]);
        end

        function addExchangeRxnsGivesUniqueIds(testCase)
            m = addExchangeRxns(abModel('M'), 'out', {'A_c'});
            [m, added] = addExchangeRxns(m, 'out', {'A_c','B_c'});
            testCase.verifyEqual(numel(unique(m.rxns)), numel(m.rxns));
            testCase.verifyEqual(added, m.rxns(end-1:end));
            testCase.verifyError(@() addExchangeRxns(m, 'uptake'), 'RAVEN:badInput');
        end

        function changeGrRulesAppendsToSeveralReactions(testCase)
            m = abModel('M');
            evalc('m2 = changeGrRules(m, m.rxns, ''G2'', false);');
            testCase.verifyEqual(m2.grRules, {'G1 or G2';'G1 or G2'});
            m2 = changeGrRules(m, m.rxns, {'',''}, false);
            testCase.verifyEqual(m2.grRules, m.grRules);
        end

        function changeGrRulesAddsGenesOfUppercaseRules(testCase)
            evalc('m = changeGrRules(abModel(''M''), ''M_R1'', ''G1 AND G3'');');
            testCase.verifyEqual(m.genes, {'G1';'G3'});
            testCase.verifyEqual(full(m.rxnGeneMat(1,:)), [1 1]);
        end

        function changeGrRulesClearsARule(testCase)
            m = changeGrRules(abModel('M'), 'M_R1', '');
            testCase.verifyEqual(m.grRules, {'';'G1'});
            testCase.verifyEqual(full(m.rxnGeneMat), [0;1]);
        end

        function removeReactionsRenumbersAllCompartmentIndexes(testCase)
            m = abModel('M'); m.comps = {'c';'e';'m'}; m.compNames = m.comps;
            m.metComps = [1;3]; m.rxnComps = [1;3]; m.geneComps = 3; m.compOutside = {'e';'';'c'};
            r = removeReactions(m, [], true, false, true); % nothing is in e
            testCase.verifyEqual(r.comps, {'c';'m'});
            testCase.verifyEqual(r.metComps, [1;2]);
            testCase.verifyEqual(r.rxnComps, [1;2]);
            testCase.verifyEqual(r.geneComps, 2);
            testCase.verifyEqual(r.compOutside, {'';'c'});
        end

        function deleteUnusedGenesWithoutRxnGeneMat(testCase)
            m = rmfield(abModel('M'), 'rxnGeneMat'); m.genes = {'G1';'G2'};
            out = evalc('m2 = deleteUnusedGenes(m);');
            testCase.verifyEqual(m2.genes, {'G1'});
            testCase.verifySubstring(out, ': 1');
        end

        function removeGenesEvaluatesNestedRules(testCase)
            m = testCase.gprTestModel('(G1 or G2) and G3', {'G1';'G2';'G3'}, [1 1 1]);
            r = removeGenes(m, 'G3');
            testCase.verifyEqual(r.ub, 0);
            testCase.verifyEmpty(r.grRules{1});
            r = removeGenes(m, 'G1');
            testCase.verifyEqual(r.ub, 1000);
            testCase.verifyEqual(r.grRules{1}, 'G2 and G3');
        end

        function removeGenesUpdatesRxnGeneMatWithoutStandardizing(testCase)
            m = testCase.gprTestModel('(G1 and G3) or G2', {'G1';'G2';'G3'}, [1 1 1]);
            r = removeGenes(m, 'G1', 'standardizeRules', false);
            testCase.verifyEqual(r.genes, {'G2';'G3'});
            testCase.verifyEqual(full(r.rxnGeneMat), [1 0]);
        end

        function removeGenesLeavesUnparseableRulesAlone(testCase)
            m = testCase.gprTestModel('G1 and and G2', {'G1';'G2'}, [1 1]);
            testCase.verifyWarning(@() removeGenes(m, 'G1'), 'RAVEN:warning');
        end

        function removeLowScoreGenesReadsUppercaseRules(testCase)
            m = testCase.gprTestModel('G1 OR G2', {'G1';'G2'}, [1 1]);
            r = removeLowScoreGenes(m, [-1;1]);
            testCase.verifyEqual(r.grRules, {'G2'});
            testCase.verifyEqual(r.genes, {'G2'});
        end

        function replaceMetsCountsEachCopyOnce(testCase)
            m = threeMetModel({'O2';'O2';'oxygen'}, {'o2a';'o2b';'ox'});
            evalc('r = replaceMets(m, ''oxygen'', ''O2'');');
            testCase.verifyEqual(full(r.S(strcmp(r.metNames,'O2'),:)), [-1 -1 -1]);
        end

        function replaceMetsIsCaseSensitive(testCase)
            m = threeMetModel({'carbon monoxide';'CO';'Co'}, {'cmono';'co';'cobalt'});
            evalc('r = replaceMets(m, ''carbon monoxide'', ''CO'');');
            testCase.verifyEqual(r.metNames, {'CO';'Co';'w'});
        end

        function replaceMetsVerboseInSeveralCompartments(testCase)
            m = threeMetModel({'oxygen';'oxygen';'O2'}, {'ox_c';'ox_e';'o2_c'});
            m.metComps(2) = 2; m.metNotes = m.mets;
            out = evalc('r = replaceMets(m, ''oxygen'', ''O2'', true);');
            testCase.verifySubstring(out, sprintf('%s\n%s\n', m.rxns{1:2}));
            testCase.verifyEqual(r.metNotes, r.mets);
        end

        function replaceMetsReturnsTheRemovedReactions(testCase)
            m = tManipulation.duplicateModel();
            evalc('[r, removed, merged] = replaceMets(m, ''oxygen'', ''o2'');');
            testCase.verifyEqual(removed, {'r2'});
            testCase.verifyEqual(merged(strcmp(r.rxns,'r1')), {'r2'});
        end

        function setParamIgnoresSomeMissingIds(testCase)
            m = abModel('M');
            state = warning('off','RAVEN:warning'); cleaner = onCleanup(@() warning(state));
            r = setParam(m, 'ub', {'M_R1','none','M_R2'}, [5 6 7]);
            testCase.verifyEqual(r.ub, [5;7]);
            r = setParam(m, {'lb','ub'}, m.rxns, [1 7]);
            testCase.verifyEqual([r.lb r.ub], [1 1000; 0 7]);
        end

        function setExchangeBoundsChecksOnlyTheNewBounds(testCase)
            % B_c is exchanged by M_R2, which is closed at first
            m = abModel('M'); m.ub(2) = 0;
            evalc('r = setExchangeBounds(m, {''B_c''}, 1, 10);');
            testCase.verifyEqual([r.lb(2) r.ub(2)], [1 10]);
            testCase.verifyError(@() setExchangeBounds(m, {'B_c'}, 10, 1), 'RAVEN:badInput');
        end

        function setExchangeBoundsKeepsForcedExportOfOthers(testCase)
            m = addExchangeRxns(abModel('M'), 'out', 'A_c');
            m.lb(2) = 2;
            evalc('r = setExchangeBounds(m, {''A_c''}, -5, 10);');
            testCase.verifyEqual([r.lb(2) r.ub(2)], [2 1000]);
            testCase.verifyEqual([r.lb(3) r.ub(3)], [-5 10]);
        end

        function setExchangeBoundsClosesImportInEitherDirection(testCase)
            % M_R2 is written as "B_c =>" and the added reaction as
            % "=> A_c". Both take the bounds that their direction needs.
            m = addExchangeRxns(abModel('M'), 'in', 'A_c');
            txt = evalc('r = setExchangeBounds(m, {''B_c''}, 0, 10);');
            testCase.verifyEqual([r.lb(2) r.ub(2)], [0 10]);
            testCase.verifyEqual([r.lb(3) r.ub(3)], [0 0]);
            testCase.verifyEmpty(txt);
        end

        function setExchangeBoundsKeepsExportThroughAnInputReaction(testCase)
            % Closing the import of "=> A_c" lowers its upper bound alone,
            % because a negative flux through it exports A_c.
            m = addExchangeRxns(abModel('M'), 'in', 'A_c');
            m.lb(3) = -5;
            evalc('r = setExchangeBounds(m, {''B_c''}, 0, 10);');
            testCase.verifyEqual([r.lb(3) r.ub(3)], [-5 0]);
        end

        function setExchangeBoundsKeepsTheProteinPool(testCase)
            % The exchange reaction of prot_pool sets the amount of enzyme
            % in an ecModel. The uptakes next to it are closed.
            m = abModel('M');
            m.mets = {'prot_pool';'B_c'};
            m = addExchangeRxns(m, 'in', 'prot_pool');
            m.lb(2) = -1000;
            evalc('r = setExchangeBounds(m, {});');
            testCase.verifyEqual([r.lb(2) r.ub(2)], [0 1000]);
            testCase.verifyEqual([r.lb(3) r.ub(3)], [0 1000]);
            evalc('r = setExchangeBounds(m, {''prot_pool''}, 0, 125);');
            testCase.verifyEqual([r.lb(3) r.ub(3)], [0 125]);
        end

        function setExchangeBoundsWithMediaOnlyKeepsIntracellularImport(testCase)
            % mediaOnly drops the exchange reactions of metabolites outside
            % the medium.
            m = abModel('M');
            m.mets = {'A_c';'B_e'}; m.metComps = [1;2];
            m = addExchangeRxns(m, 'in', 'A_c');
            evalc('r = setExchangeBounds(m, {''B_e''}, -10, 1000, true, true);');
            testCase.verifyEqual([r.lb(3) r.ub(3)], [0 1000]);
            evalc('r = setExchangeBounds(m, {''B_e''}, -10, 1000);');
            testCase.verifyEqual([r.lb(3) r.ub(3)], [0 0]);
        end

        function standardizeGrRulesReadsOperatorNextToBracket(testCase)
            % A bracket separates an operator from a gene as a space does.
            m = stoichModel([-1;1],{'A';'B'},[1;1],{'c'},0,1000,0);
            m.genes = {'G1';'G2';'G3';'G4'};
            m.grRules = {'(G1 and G2)or(G3 and G4)'};
            [grRules,rxnGeneMat] = standardizeGrRules(m, true);
            testCase.verifyEqual(grRules{1}, '(G1 and G2) or (G3 and G4)');
            testCase.verifyEqual(full(rxnGeneMat), [1 1 1 1]);
        end

        function standardizeGrRulesKeepsGenesThatDifferInCase(testCase)
            % GAPDH (human) and Gapdh (mouse) are two genes; an id that is
            % not in the model is still matched when only its case differs.
            m = stoichModel([-1 0 0;1 -1 0;0 1 -1],{'A';'B';'C'},[1;1;1],{'c'},[0;0;0],[1;1;1],[0;0;0]);
            m.genes = {'GAPDH';'Gapdh';'Tp53'};
            m.grRules = {'GAPDH';'Gapdh';'TP53'};
            [~,rxnGeneMat] = standardizeGrRules(m, true);
            testCase.verifyEqual(full(rxnGeneMat), eye(3));
        end

        function addRxnsKeepsAllDigitsOfStoichCoeffs(testCase)
            % Coefficients given as numbers must reach S unchanged.
            m = stoichModel([-1;1],{'A';'B'},[1;1],{'c'},0,1000,0);
            r = struct(); r.rxns = {'BIO'}; r.mets = {m.mets};
            r.stoichCoeffs = {[-0.0123456789;1/3]}; r.lb = 0; r.ub = 1000;
            evalc('n = addRxns(m, r, 1);');
            testCase.verifyEqual(full(n.S(:,strcmp(n.rxns,'BIO'))), [-0.0123456789;1/3]);
        end

        function convertToIrrevKeepsOptimumOfReversibleObjective(testCase)
            % Uptake of A is limited to 10. The two copies of the reversible
            % objective reaction must not reach a higher optimum by cycling.
            m = stoichModel([1 -1 0;0 1 -1],{'A';'B'},[1;1],{'c'},[0;-1000;0],[10;1000;1000],[0;1;0]);
            m.c(2) = 1;
            irrev = convertToIrrev(m);
            sol = solveLP(irrev);
            testCase.verifyEqual(full(irrev.c'*sol.x), 10, 'AbsTol', 1e-6);
        end

        function convertToIrrevSplitsOnNegativeLowerBound(testCase)
            % setParam changes lb and leaves rev at 0; the reaction can run
            % backwards all the same.
            m = stoichModel([-1;1],{'A';'B'},[1;1],{'c'},0,1000,0);
            m = setParam(m, 'lb', 'R1', -1000);
            irrev = convertToIrrev(m);
            testCase.verifyEqual(irrev.rxns, {'R1';'R1_REV'});
            testCase.verifyEqual(irrev.lb, [0;0]);
            testCase.verifyEqual(irrev.ub, [1000;1000]);
        end

        function contractModelTurnsOppositeDuplicate(testCase)
            % B <=> A with bounds -1000 and 5 is A <=> B with bounds -5 and
            % 1000, and its objective coefficient has the opposite sign.
            m = stoichModel([-1 1;1 -1],{'A';'B'},[1;1],{'c'},[-10;-1000],[1000;5],[1;1]);
            m.c = [0;-1];
            evalc('r = contractModel(m);');
            testCase.verifyEqual(r.rxns, {'R1'});
            testCase.verifyEqual(full(r.S), [-1;1]);
            testCase.verifyEqual([r.lb r.ub r.c], [-10 1000 1]);
        end

        function contractModelMergesReversibility(testCase)
            % An irreversible reaction that takes the lower bound of a
            % reversible duplicate is reversible itself.
            m = stoichModel([-1 -1;1 1],{'A';'B'},[1;1],{'c'},[0;-1000],[1000;1000],[0;1]);
            evalc('r = contractModel(m, ''distReverse'', false);');
            testCase.verifyEqual([r.lb r.ub r.rev], [-1000 1000 1]);
        end

        function contractModelSkipsEmptyRulesAndEcCodes(testCase)
            % A duplicate without genes or EC numbers adds nothing.
            m = stoichModel([-1 -1;1 1],{'A';'B'},[1;1],{'c'},[0;0],[1000;1000],[0;0]);
            m.genes = {'G1'}; m.grRules = {'';'G1'}; m.rxnGeneMat = sparse([0;1]);
            m.eccodes = {'';'1.1.1.1'};
            r = contractModel(m);
            testCase.verifyEqual(r.grRules, {'G1'});
            testCase.verifyEqual(r.eccodes, {'1.1.1.1'});
            testCase.verifyEqual(full(r.rxnGeneMat), 1);
        end

        function contractModelJoinsIsozymesOnce(testCase)
            % A complex that both duplicates have is written once, and a
            % nested rule keeps its logic.
            m = stoichModel([-1 -1;1 1],{'A';'B'},[1;1],{'c'},[0;0],[1000;1000],[0;0]);
            m.genes = {'G1';'G2';'G3';'G4'};
            m.grRules = {'(G1 and G2) or G3';'G1 and G2'};
            m.rxnGeneMat = sparse([1 1 1 0;1 1 0 0]);
            r = contractModel(m);
            testCase.verifyEqual(r.grRules, {'(G1 and G2) or G3'});

            m.grRules = {'G1 and ((G2 and G3) or G4)';'G2'};
            r = contractModel(m);
            sets = cellfun(@(x) strjoin(sort(x),'+'), grRuleToDNF(r.grRules{1}), 'UniformOutput', false);
            testCase.verifyEqual(sort(sets), {'G1+G2+G3','G1+G4','G2'});
        end

        function sortModelTurnsBoundsWithStoichiometry(testCase)
            % B <=> A can make 1000 A and consume 10; so must A <=> B.
            m = stoichModel([1;-1],{'A';'B'},[1;1],{'c'},-10,1000,1);
            m.c = 2;
            r = sortModel(m, 'sortReversible', true);
            testCase.verifyEqual(full(r.S), [-1;1]);
            testCase.verifyEqual([r.lb r.ub r.c], [-1000 10 -2]);
        end

        function sortModelHandlesEmptyReversibleReaction(testCase)
            m = stoichModel([1 0;-1 0],{'A';'B'},[1;1],{'c'},[-10;-10],[10;10],[1;1]);
            r = sortModel(m, 'sortReversible', true);
            testCase.verifyEqual(full(r.S), [-1 0;1 0]);
        end

        function sortReactionOrderTurnsASingleReversibleReaction(testCase)
            % X => A, B => C and B <=> A. Only with B <=> A turned are both A
            % and B produced before they are consumed.
            %                   R1 R2 R3
            m = stoichModel([-1  0  0;1 0 1;0 -1 -1;0 1 0],{'X';'A';'B';'C'}, ...
                ones(4,1),{'c'},[0;0;-5],[1000;1000;1000],[0;0;1]);
            m.subSystems = {'S';'S';'S'};
            r = sortModel(m, 'sortReactionOrder', true, 'seed', 1);
            testCase.verifyEqual(r.rxns, {'R1';'R3';'R2'});
            testCase.verifyEqual(full(r.S(:,2)), [0;-1;1;0]);
            testCase.verifyEqual([r.lb(2) r.ub(2)], [-1000 5]);
        end

        function sortReactionOrderFollowsReactionsInSeveralSubsystems(testCase)
            % R1 needs B from R2 (subsystem S1) and D from R3 (subsystem S2).
            % Sorting S1 moves R1, and S2 must then be sorted with R1 in its
            % new place.
            %                   R1 R2 R3
            m = stoichModel([-1 1 0;-1 0 1;1 0 0;0 -1 0;0 0 -1],{'B';'D';'C';'A';'E'}, ...
                ones(5,1),{'c'},zeros(3,1),1000*ones(3,1),zeros(3,1));
            m.subSystems = {{'S1','S2'};{'S1'};{'S2'}};
            r = sortModel(m, 'sortReactionOrder', true, 'seed', 1);
            testCase.verifyEqual(r.rxns, {'R2';'R3';'R1'});
        end

        function reverseRxnsTurnsAllDirectedFields(testCase)
            m = stoichModel([-1;1],{'A';'B'},[1;1],{'c'},-5,1000,1);
            m.c = 1; m.rxnDeltaG = -20; m.equations = {'A[c] <=> B[c]'};
            r = reverseRxns(m, {'R1'});
            testCase.verifyEqual(full(r.S), [1;-1]);
            testCase.verifyEqual([r.lb r.ub r.c r.rxnDeltaG], [-1000 5 -1 20]);
            testCase.verifyEqual(r.equations, {'B[c] <=> A[c]'});
            testCase.verifyEqual(reverseRxns(r, {'R1'}), m);
        end

        function closeModelSharesBoundaryMetabolite(testCase)
            % Separate uptake and excretion reactions of A exchange with the
            % same boundary metabolite.
            m = stoichModel([1 -1 -1 0;0 0 1 -1],{'A';'B'},[1;1],{'c'},zeros(4,1),1000*ones(4,1),zeros(4,1));
            r = closeModel(m);
            testCase.verifyEqual(r.mets, {'A_c';'B_c';'A_c_b';'B_c_b'});
            testCase.verifyEqual(full(r.S(3:4,:)), [-1 1 0 0;0 0 0 1]);
            testCase.verifyEqual(r.unconstrained, [0;0;1;1]);
            testCase.verifyEqual(r.metComps, [1;1;2;2]);
            testCase.verifyEqual(r.metNames, {'A';'B';'A';'B'});
        end

        function closeModelExtendsCompartmentFields(testCase)
            % The compartment fields stay in step, so the compartments of the
            % result can be sorted. compNames is optional.
            m = stoichModel([-1 0;1 -1],{'A';'B'},[1;1],{'c'},[0;0],[1000;1000],[0;0]);
            m.compOutside = {''}; m.compMiriams = cell(1,1);
            r = sortIdentifiers(closeModel(m));
            testCase.verifyEqual(r.comps, {'b';'c'});
            testCase.verifyEqual(r.compNames, {'boundary';'c'});
            testCase.verifyEqual(r.compOutside, {'';''});
            testCase.verifyNumElements(r.compMiriams, 2);
            r = closeModel(rmfield(m, 'compNames'));
            testCase.verifyFalse(isfield(r, 'compNames'));
        end

        function mergeCompartmentsUpdatesCompartmentIndexes(testCase)
            % All reactions and genes are in the one compartment that is left.
            m = stoichModel([-1 0;1 0;0 -1;0 1],{'X';'A';'A';'Y'},[1;1;2;2],{'c';'m'},[0;0],[1000;1000],[0;0]);
            m.genes = {'G1'}; m.grRules = {'';'G1'}; m.rxnGeneMat = sparse([0;1]);
            m.rxnComps = [1;2]; m.geneComps = 2;
            r = mergeCompartments(m);
            testCase.verifyEqual(r.rxnComps, [1;1]);
            testCase.verifyEqual(r.geneComps, 1);
        end

        function mergeCompartmentsAddsUpAllCopies(testCase)
            % A in three compartments is one metabolite: 1 + 2 => 5 becomes a
            % net production of 2. With keepUnconstrained the boundary copy
            % keeps its own row.
            m = stoichModel([-1 0;-2 0;5 -1;0 1;-1 1],{'A';'A';'A';'A';'B'},[1;2;3;4;1], ...
                {'c';'m';'e';'b'},[0;0],[1000;1000],[0;0]);
            r = mergeCompartments(m);
            testCase.verifyEqual(r.mets, {'A_b';'B_c'});
            testCase.verifyEqual(full(r.S), [2 0;-1 1]);

            m.unconstrained = [0;0;0;1;0];
            r = mergeCompartments(m, 'keepUnconstrained', true);
            testCase.verifyEqual(r.mets, {'A_c';'A_b';'B_c'});
            testCase.verifyEqual(full(r.S), [2 -1;0 1;-1 1]);
            testCase.verifyEqual(r.metComps, [1;2;1]);
        end

        function removeBadRxnsKeepsBalancedFractionalReaction(testCase)
            % R1, 0.1 A + 0.2 A2 => 0.3 B, is balanced although 0.1+0.2 is not
            % 0.3 in floating point. The model makes A2 from nothing because
            % of R2 and R3, which cannot be checked and stay with rxnRules 1.
            m = stoichModel([-0.1 1 0;-0.2 4 0;0.3 -3 0;0 -1 1;0 1 -1],{'A';'A2';'B';'P';'Q'}, ...
                ones(5,1),{'c'},zeros(3,1),1000*ones(3,1),zeros(3,1));
            m.metFormulas = {'CH4';'CH4';'CH4';'';''};
            evalc('[~,removed] = removeBadRxns(m, ''balanceElements'', {''C''});');
            testCase.verifyEmpty(removed);
        end

        function removeBadRxnsAcceptsElementsAbsentFromModel(testCase)
            % The default elements include sulfur, which few small models
            % have. An unknown element is still refused.
            m = stoichModel([-1;1],{'A';'B'},[1;1],{'c'},0,1000,0);
            evalc('[~,removed] = removeBadRxns(m);');
            testCase.verifyEmpty(removed);
            testCase.verifyError(@() removeBadRxns(m, 'balanceElements', {'Zz'}), 'RAVEN:badInput');
        end

        function simplifyModelDeadEndDoesNotDependOnDirection(testCase)
            % 'A =>' with bounds -10 and 0 only takes up A, as '=> A' with
            % bounds 0 and 10 does, so B => A has no outlet.
            m = stoichModel([-1 1 0;0 -1 1],{'A';'B'},[1;1],{'c'},[-10;0;0],[0;1000;1000],[0;0;0]);
            r = simplifyModel(m, 'deleteInaccessible', true);
            testCase.verifyEmpty(r.rxns);
            r = simplifyModel(reverseRxns(m, {'R1'}), 'deleteInaccessible', true);
            testCase.verifyEmpty(r.rxns);
        end

        function simplifyModelRemovesLastDeadEndReaction(testCase)
            % A => B => C => D without exchange: after the outer reactions are
            % gone, one reaction is left, which is a dead end as well.
            m = stoichModel([-1 0 0;1 -1 0;0 1 -1;0 0 1],{'A';'B';'C';'D'},ones(4,1),{'c'}, ...
                zeros(3,1),1000*ones(3,1),zeros(3,1));
            [r,deletedRxns,deletedMets] = simplifyModel(m, 'deleteInaccessible', true);
            testCase.verifyEmpty(r.rxns);
            testCase.verifyEqual(deletedRxns, {'R1';'R3';'R2'});
            testCase.verifyEqual(sort(deletedMets), m.mets);

            % A reserved reaction stays, with its metabolites
            [r,deletedRxns] = simplifyModel(m, 'deleteInaccessible', true, 'reservedRxns', {'R2'});
            testCase.verifyEqual(r.rxns, {'R2'});
            testCase.verifyEqual(r.mets, {'B_c';'C_c'});
            testCase.verifyEqual(deletedRxns, {'R1';'R3'});
        end

        function simplifyModelGroupLinearClearsAllGeneFields(testCase)
            % Every gene field of the registry is emptied with genes.
            m = stoichModel([1 -1 0;0 1 -1],{'A';'B'},[1;1],{'c'},zeros(3,1),1000*ones(3,1),zeros(3,1));
            m.genes = {'G1'}; m.geneFrom = {'test'}; m.geneComps = 1;
            m.grRules = {'';'G1';''}; m.rxnGeneMat = sparse([0;1;0]);
            evalc('r = simplifyModel(m, ''groupLinear'', true);');
            testCase.verifyEmpty(r.genes);
            testCase.verifyEmpty(r.geneFrom);
            testCase.verifyEmpty(r.geneComps);
        end

        function findDuplicateRxnsListsAllPairsOfAGroup(testCase)
            % R1, R3 and R4 are one group and R2 and R5 another; R4 is written
            % backwards. R6 has other coefficients.
            m = stoichModel([-1 -1 -1 1 -1 -2;1 0 1 -1 0 1;0 1 0 0 1 0],{'A';'B';'C'},ones(3,1),{'c'}, ...
                zeros(6,1),1000*ones(6,1),zeros(6,1));
            testCase.verifyEqual(findDuplicateRxns(m), [1 3;1 4;2 5;3 4]);
            testCase.verifyEqual(findDuplicateRxns(m, false), [1 3;2 5]);
        end

        function permuteModelRefusesUnknownType(testCase)
            % 'rxn' would permute the annotation without the S matrix.
            testCase.verifyError(@() permuteModel(testCase.model, numel(testCase.model.rxns):-1:1, 'rxn'), 'RAVEN:badInput');
        end

        function emptySelectionSelectsNone(testCase)
            % [] selects all; an empty cell array or mask selects none.
            m = testCase.model;
            nRxns = numel(m.rxns);
            none = m.mets(false(numel(m.mets), 1));
            for empty = {none, {}, false(0, 1)}
                [added, ids] = addExchangeRxns(m, 'in', empty{1});
                testCase.verifyNumElements(added.rxns, nRxns);
                testCase.verifyEmpty(ids);
                testCase.verifyEmpty(constructEquations(m, empty{1}));
                testCase.verifyEmpty(haveFlux(m, 1e-6, empty{1}));
                testCase.verifyEmpty(getAllowedBounds(m, empty{1}, false));
                balance = getElementalBalance(m, empty{1});
                testCase.verifyEmpty(balance.balanceStatus);
            end
            [added, ids] = addExchangeRxns(m, 'in', []);
            testCase.verifyNumElements(ids, numel(m.mets));
            testCase.verifyNumElements(added.rxns, nRxns + numel(m.mets));
            testCase.verifyNumElements(addTransport(m, 'c', {'e'}, {}).rxns, nRxns);
            testCase.verifyNumElements(copyToComps(m, {'e'}, {}).rxns, nRxns);
            testCase.verifyNumElements(convertToIrrev(m, {}).rxns, nRxns);
        end

        function setExchangeBoundsWithEmptyMediumClosesImport(testCase)
            m = testCase.model;
            evalc('closed = setExchangeBounds(m, {});');
            [~, exchange] = getExchangeRxns(m);
            testCase.verifyGreaterThanOrEqual(closed.lb(exchange), 0);
            testCase.verifyEqual(closed.ub(exchange), m.ub(exchange));
        end

        function closeModelTwiceChangesNothing(testCase)
            once = closeModel(testCase.model);
            testCase.verifyEqual(closeModel(once), once);
            % A reaction that is added later gets its boundary metabolite in the same compartment
            m = addExchangeRxns(once, 'out', once.mets(find(once.unconstrained == 0, 1)));
            twice = closeModel(m);
            testCase.verifyEqual(nnz(strcmp(twice.comps, 'b')), 1);
            testCase.verifyEqual(nnz(twice.unconstrained), nnz(once.unconstrained) + 1);
            testCase.verifyEmpty(getExchangeRxns(rmfield(twice, 'unconstrained')));
        end

        function simplifyModelKeepsReactionsWithTraceFlux(testCase)
            % Growth needs 1e-7 of the vitamin that V makes, so V has a flux of at most 1e-7.
            m = struct('id','toy','name','toy');
            m.rxns = {'UP';'V';'BIO';'DEAD'}; m.rxnNames = m.rxns;
            m.mets = {'a';'v';'x'}; m.metNames = m.mets; m.metComps = [1;1;1];
            m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([1 -1 -1 -1; 0 1 -1e-7 0; 0 0 0 1]);
            m.lb = zeros(4,1); m.ub = [1;1000;1000;1000]; m.rev = zeros(4,1);
            m.c = [0;0;1;0]; m.b = zeros(3,1);
            m.genes = cell(0,1); m.grRules = repmat({''},4,1); m.rxnGeneMat = sparse(4,0);
            [reduced, deleted] = simplifyModel(m, 'deleteMinMax', true);
            testCase.verifyEqual(deleted, {'DEAD'});
            testCase.verifyEqual(reduced.ub, m.ub(1:3));
        end
    end

    methods (Access = private)
        function m = gprTestModel(~, grRule, genes, rxnGeneRow)
            % Smallest model that removeGenes/expandModel will operate on.
            m = struct();
            m.rxns = {'R1'}; m.rxnNames = {'R1'};
            m.mets = {'A';'B'}; m.metNames = {'A';'B'}; m.metComps = [1;1];
            m.comps = {'c'}; m.compNames = {'c'};
            m.S = sparse([-1;1]); m.lb = 0; m.ub = 1000; m.rev = 0; m.c = 0;
            m.b = [0;0];
            m.genes = genes;
            m.grRules = {grRule};
            m.rxnGeneMat = sparse(rxnGeneRow);
        end
    end

    methods (Static, Access = private)

        function m = mergeToyModel(mets, comps, metComps)
            % Two copies of acetyl-CoA (mets 1 and 2) and X (met 3):
            % R1 X => copy 1, R2 copy 2 => X.
            m = struct();
            m.id        = 'merge';
            m.rxns      = {'R1';'R2'};
            m.rxnNames  = m.rxns;
            m.mets      = mets;
            m.metNames  = {'acetyl-CoA';'acetyl-CoA';'X'};
            m.metComps  = metComps;
            m.comps     = comps;
            m.compNames = comps;
            m.S         = sparse([1 0; 0 -1; -1 1]);
            m.lb = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [0;0]; m.b = zeros(3,1);
            m.genes = {}; m.grRules = {'';''}; m.rxnGeneMat = sparse(2,0);
        end

        function m = duplicateModel()
            % a and b are named oxygen and o2; r1 (a => x) and r2 (b => x) become
            % duplicates once they are one metabolite. unrelated1 and unrelated2
            % (both d =>) are duplicates of each other from the start.
            m = struct();
            m.id        = 'dup';
            m.rxns      = {'r1';'r2';'unrelated1';'unrelated2'};
            m.rxnNames  = m.rxns;
            m.mets      = {'a';'b';'x';'d'};
            m.metNames  = {'oxygen';'o2';'x';'d'};
            m.metComps  = [1;1;1;1];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-1 0 0 0; 0 -1 0 0; 1 1 0 0; 0 0 -1 -1]);
            m.lb = -1000*ones(4,1); m.ub = 1000*ones(4,1); m.rev = ones(4,1);
            m.c = zeros(4,1); m.b = zeros(4,1);
            m.genes = {}; m.grRules = repmat({''},4,1); m.rxnGeneMat = sparse(4,0);
        end

        function m = twoMetModel()
            % Single reaction a -> b in one compartment.
            m = struct();
            m.id        = 'toy';
            m.rxns      = {'R1'};
            m.rxnNames  = {'R1'};
            m.mets      = {'a';'b'};
            m.metNames  = {'a';'b'};
            m.metComps  = [1;1];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-1;1]);
            m.lb = 0; m.ub = 1000; m.rev = 0; m.c = 0; m.b = zeros(2,1);
            m.genes = {}; m.grRules = {''}; m.rxnGeneMat = sparse(1,0);
            m.metFormulas = {'C';'C'};
        end

        function m = namedMetModel(glucoseId, modelId)
            % Glucose[c] under a caller-chosen id, consumed by one reaction.
            m = struct();
            m.id        = modelId;
            m.rxns      = {['R_' modelId]};
            m.rxnNames  = m.rxns;
            m.mets      = {glucoseId; ['product_' modelId]};
            m.metNames  = {'Glucose'; ['Product' modelId]};
            m.metComps  = [1;1];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-1;1]);
            m.lb = 0; m.ub = 1000; m.rev = 0; m.c = 0; m.b = zeros(2,1);
            m.genes = {}; m.grRules = {''}; m.rxnGeneMat = sparse(1,0);
            m.metFormulas = {'C6H12O6';'C'};
        end

        function m = duplicateRxnModel(modelId)
            % Two reactions, both named 'R1' internally. mergeModels'
            % own docstring says duplicate reaction ids "might appear" in
            % a model, so this is a real (if unusual) input shape to
            % guard the merge against, not a contrived one.
            m = struct();
            m.id        = modelId;
            m.rxns      = {'R1'; 'R1'};
            m.rxnNames  = {'R1a'; 'R1b'};
            m.mets      = {'x'; 'y'; 'z'};
            m.metNames  = m.mets;
            m.metComps  = [1;1;1];
            m.comps     = {'c'};
            m.compNames = {'cytosol'};
            m.S         = sparse([-1 0; 1 -1; 0 1]);
            m.lb = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [0;0]; m.b = zeros(3,1);
            m.genes = {}; m.grRules = {'';''}; m.rxnGeneMat = sparse(2,0);
            m.metFormulas = {'C';'C';'C'};
        end

    end
end

function m = abModel(id)
% R1: A => B and R2: B => in compartment c; compartment e is empty.
m = struct();
m.id = id; m.name = id;
m.rxns = strcat(id, {'_R1';'_R2'}); m.rxnNames = m.rxns;
m.mets = {'A_c';'B_c'}; m.metNames = {'A';'B'}; m.metComps = [1;1];
m.comps = {'c';'e'}; m.compNames = {'cytosol';'extracellular'};
m.S = sparse([-1 0; 1 -1]);
m.lb = [0;0]; m.ub = [1000;1000]; m.rev = [0;0]; m.c = [0;0]; m.b = [0;0];
m.genes = {'G1'}; m.grRules = {'G1';'G1'}; m.rxnGeneMat = sparse([1;1]);
end

function m = withAllFields(m)
% Fill every optional registry field with a value that names its entry.
reg = ravenModelFields();
ids = struct('rxn','rxns','met','mets','gene','genes','comp','comps');
for i = 1:numel(reg)
    if isfield(m, reg(i).name)
        continue
    end
    entries = m.(ids.(reg(i).type));
    if any(strcmp(reg(i).name, {'rxnComps','geneComps'}))
        values = ones(numel(entries), 1);
    elseif ischar(reg(i).default)
        values = strcat(entries, '|', reg(i).name);
    elseif iscell(reg(i).default)
        values = cellfun(@(x) struct('name', {{'tag'}}, 'value', {{x}}), entries, 'UniformOutput', false);
    elseif islogical(reg(i).default)
        values = true(numel(entries), 1);
    else
        values = (1:numel(entries))';
    end
    m.(reg(i).name) = values;
end
m.compOutside = repmat({''}, numel(m.comps), 1);
m.equations = constructEquations(m);
end

function names = wrongLengthFields(m)
% Names of the registry fields and matrices that do not have one entry per id.
reg = ravenModelFields();
ids = struct('rxn','rxns','met','mets','gene','genes','comp','comps');
names = {};
for i = 1:numel(reg)
    if isfield(m, reg(i).name) && numel(m.(reg(i).name)) ~= numel(m.(ids.(reg(i).type)))
        names{end+1} = reg(i).name; %#ok<AGROW>
    end
end
if ~isequal(size(m.S), [numel(m.mets) numel(m.rxns)]); names{end+1} = 'S'; end
if ~isequal(size(m.rxnGeneMat), [numel(m.rxns) numel(m.genes)]); names{end+1} = 'rxnGeneMat'; end
if size(m.b,1) ~= numel(m.mets); names{end+1} = 'b'; end
end

function m = threeMetModel(names, ids)
% Three reactions that each turn one of the metabolites into another amount of w.
m = struct();
m.id = 'three'; m.name = 'three';
m.rxns = {'R1';'R2';'R3'}; m.rxnNames = m.rxns;
m.mets = [ids;{'w'}]; m.metNames = [names;{'w'}]; m.metComps = ones(4,1);
m.comps = {'c';'e'}; m.compNames = {'cytosol';'extracellular'};
m.S = sparse([-eye(3); 1 2 3]);
m.lb = zeros(3,1); m.ub = 1000*ones(3,1); m.rev = zeros(3,1); m.c = zeros(3,1); m.b = zeros(4,1);
m.genes = {}; m.grRules = {'';'';''}; m.rxnGeneMat = sparse(3,0);
end

function m=stoichModel(S,names,metComps,comps,lb,ub,rev)
% Smallest complete model with the given stoichiometry: metabolites are named
% <name>_<comp> and reactions R1..Rn
[nMets,nRxns]=size(S);
m=struct(); m.id='toy'; m.name='toy';
m.rxns=arrayfun(@(k) sprintf('R%d',k),(1:nRxns)','UniformOutput',false);
m.rxnNames=m.rxns;
m.metNames=names(:); m.comps=comps(:); m.compNames=comps(:); m.metComps=metComps(:);
m.mets=strcat(m.metNames,'_',reshape(m.comps(m.metComps),[],1));
m.S=sparse(S); m.lb=lb(:); m.ub=ub(:); m.rev=rev(:);
m.c=zeros(nRxns,1); m.b=zeros(nMets,1);
m.genes={}; m.grRules=repmat({''},nRxns,1); m.rxnGeneMat=sparse(nRxns,0);
m.metFormulas=repmat({'CH4'},nMets,1);
end
