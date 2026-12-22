classdef tUtils < RavenTestCase
% tUtils  Tests for the low-level helpers in utils/.

    methods (Test)

        function deprecationWarningWarnsOncePerSession(testCase)
            % A name no deprecated wrapper uses, so this test does not
            % depend on whether some other test warned first.
            name = 'tUtilsDeprecationDummy';
            testCase.verifyWarning( ...
                @() deprecationWarning(name,'somethingElse(model)'), ...
                'RAVEN:deprecated');
            % Second call in the same session stays quiet.
            testCase.verifyWarningFree( ...
                @() deprecationWarning(name,'somethingElse(model)'));
        end

        function deprecationWarningNamesTheReplacement(testCase)
            name = 'tUtilsDeprecationNamed';
            lastwarn('');
            deprecationWarning(name,'findLeakMetabolite(model,''produce'',...)');
            testCase.verifySubstring(lastwarn, 'findLeakMetabolite');
        end

        function legacyMethodNoticeWarnsOncePerSession(testCase)
            % A name no legacy function uses, so this test does not depend on
            % whether some other test noticed first.
            name = 'tUtilsLegacyDummy';
            testCase.verifyWarning( ...
                @() legacyMethodNotice(name,'somethingElse'), ...
                'RAVEN:legacyMethod');
            % Second call in the same session stays quiet.
            testCase.verifyWarningFree( ...
                @() legacyMethodNotice(name,'somethingElse'));
        end

        function legacyMethodNoticePromisesNoRemoval(testCase)
            % The point of a separate identifier from RAVEN:deprecated is that
            % it commits to nothing being removed.
            name = 'tUtilsLegacyNamed';
            lastwarn('');
            legacyMethodNotice(name,'ftINIT');
            testCase.verifySubstring(lastwarn, 'ftINIT');
            testCase.verifySubstring(lastwarn, 'remains supported');
            testCase.verifyEmpty(strfind(lastwarn, 'will be removed'));
        end

        function convertCharArrayFromChar(testCase)
            testCase.verifyEqual(convertCharArray('abc'), {'abc'});
        end

        function convertCharArrayFromCell(testCase)
            testCase.verifyEqual(convertCharArray({'a','b'}), {'a','b'});
        end

        function convertCharArrayFromString(testCase)
            testCase.verifyEqual(convertCharArray("str"), {'str'});
        end

        function ravenListFormatsItems(testCase)
            msg = ravenList('Bad genes:', {'G1','G2'});
            testCase.verifySubstring(msg, 'G1');
            testCase.verifySubstring(msg, 'G2');
        end

        function ravenListIndentsItemsWithATab(testCase)
            % strcat(char(9), items) strips the tab entirely, since strcat
            % removes trailing whitespace from a plain char argument and a
            % lone tab is entirely trailing whitespace.
            msg = ravenList('Bad genes:', {'G1'});
            lines = strsplit(msg, newline);
            testCase.verifyEqual(lines{2}(1), char(9));
        end

        function ravenListTrimsToTenByDefault(testCase)
            items = arrayfun(@(n) sprintf('G%d',n), 1:12, 'UniformOutput', false);
            msg = ravenList('Too many:', items);
            testCase.verifySubstring(msg, '...and 3 more');
        end

        function ravenListNoTrimWhenFalse(testCase)
            items = arrayfun(@(n) sprintf('G%d',n), 1:12, 'UniformOutput', false);
            msg = ravenList('All:', items, false);
            testCase.verifySubstring(msg, 'G12');
            testCase.verifyFalse(contains(msg, '...and'));
        end

        function printOrangeReturnsTextContainingInput(testCase)
            evalc('s = printOrange(''hello'');');
            testCase.verifySubstring(s, 'hello');
        end

        function printOrangeKeepsPercentWhenPrinting(testCase)
            % With nargout==0, printOrange prints via fprintf; a literal
            % "%" in the input must not be reinterpreted as a format
            % directive, which would truncate the rest of the text.
            out = evalc('printOrange(''50% complete'');');
            testCase.verifySubstring(out, '50% complete');
        end

        function printOrangeExpandsNewlineWhenPrinting(testCase)
            % "\n" in the input is a line break, as with fprintf.
            out = evalc('printOrange(''first\nsecond\n'');');
            testCase.verifySubstring(out, ['first' newline 'second' newline]);
            testCase.verifyFalse(contains(out, '\n'));
        end

        function parallelWorkersRAVENFalseReturnsZero(testCase)
            testCase.verifyEqual(parallelWorkersRAVEN(false), 0);
        end

        function parallelWorkersRAVENTrueNoPCTReturnsZero(testCase)
            testCase.assumeFalse(license('test','Distrib_Computing_Toolbox'), ...
                'Parallel Computing Toolbox present; skipping no-PCT path.');
            testCase.verifyEqual(parallelWorkersRAVEN(true), 0);
        end

        function parallelWorkersRAVENTruePCTReturnsInf(testCase)
            testCase.assumeTrue(license('test','Distrib_Computing_Toolbox'), ...
                'Parallel Computing Toolbox not present; skipping PCT path.');
            testCase.verifyEqual(parallelWorkersRAVEN(true), Inf);
        end

        function runRAVENtestsExists(testCase)
            % Do not execute it (would run the legacy suite); just confirm presence.
            testCase.verifyEqual(exist('runRAVENtests','file'), 2);
        end

        function parseGrRuleBuildsTree(testCase)
            t = parseGrRule('(G1 and G2) or G3');
            testCase.verifyEqual(t.type, 'or');
            testCase.verifyEqual(numel(t.children), 2);
            testCase.verifyEqual(t.children{1}.type, 'and');
            testCase.verifyEqual(t.children{2}.id, 'G3');
        end

        function parseGrRuleEmptyIsEmpty(testCase)
            testCase.verifyEmpty(parseGrRule(''));
            testCase.verifyEmpty(parseGrRule('   '));
        end

        function parseGrRuleTakesWholeWordOperators(testCase)
            % Gene IDs containing "and"/"or" are genes, not operators.
            t = parseGrRule('RAND1 or ORF2');
            testCase.verifyEqual(t.type, 'or');
            testCase.verifyEqual(t.children{1}.id, 'RAND1');
            testCase.verifyEqual(t.children{2}.id, 'ORF2');
        end

        function parseGrRuleAcceptsSymbolOperators(testCase)
            testCase.verifyEqual(parseGrRule('G1 & G2').type, 'and');
            testCase.verifyEqual(parseGrRule('G1 | G2').type, 'or');
            testCase.verifyEqual(parseGrRule('G1 AND G2').type, 'and');
        end

        function parseGrRuleRejectsMalformed(testCase)
            testCase.verifyError(@() parseGrRule('(G1 and G2'), 'RAVEN:badGrRule');
            testCase.verifyError(@() parseGrRule('G1 and'), 'RAVEN:badGrRule');
            testCase.verifyError(@() parseGrRule('G1 G2'), 'RAVEN:badGrRule');
        end

        function isDnfGrRuleClassifies(testCase)
            testCase.verifyTrue(isDnfGrRule('(G1 and G2) or G3'));
            testCase.verifyTrue(isDnfGrRule('G1'));
            testCase.verifyTrue(isDnfGrRule(''));
            testCase.verifyFalse(isDnfGrRule('(G1 or G2) and G3'));
            testCase.verifyFalse(isDnfGrRule('G1 and (G2 or G3)'));
        end

        function isDnfGrRuleIgnoresRedundantBrackets(testCase)
            % Bracketing alone never makes a rule non-DNF.
            testCase.verifyTrue(isDnfGrRule('((G1 and G2) or G3)'));
            testCase.verifyTrue(isDnfGrRule('(G1 or G2) or (G3 and G4)'));
        end

        function grRuleToDNFDistributes(testCase)
            testCase.verifyEqual(grRuleToDNF('g1 and (g2 or g3)'), ...
                {{'g1','g2'}, {'g1','g3'}});
            % Two or:s, but four isozymes: the count of ' or ' is not the
            % count of clauses.
            testCase.verifyEqual(numel(grRuleToDNF('(g1 or g2) and (g3 or g4)')), 4);
        end

        function grRuleToDNFTakesTheParseGrRuleGrammar(testCase)
            % Doubled symbols and operators in any case are operators; an
            % operator glued to a gene id is part of that id.
            testCase.verifyEqual(grRuleToDNF('G1 && (G2 || G3)'), {{'G1','G2'},{'G1','G3'}});
            testCase.verifyEqual(grRuleToDNF('G1 Or G2 aNd G3'), {{'G1'},{'G2','G3'}});
            testCase.verifyEqual(grRuleToDNF('G1&G2 or G3'), {{'G1&G2'},{'G3'}});
        end

        function grRuleToDNFWhitespaceIsIsspace(testCase)
            % isspace is true for char(28) and char(8195) and false for
            % the no-break space char(160) and char(8239), which are then
            % part of a word.
            testCase.verifyEqual(grRuleToDNF(['G1' char(28) 'or' char(8195) 'G2']), {{'G1'},{'G2'}});
            for c = [133 160 8199 8239]
                testCase.verifyError(@() grRuleToDNF(['G1' char(c) 'and G2']), 'RAVEN:badGrRule');
                testCase.verifyEqual(grRuleToDNF(['G1' char(c) 'G2']), {{['G1' char(c) 'G2']}});
            end
        end

        function grRuleToDNFRejectsMalformed(testCase)
            rules = {'G1 and', '(G1 or G2', 'G1 G2', '()', 'G1 or or G2', 'G1 xor G2'};
            for k = 1:numel(rules)
                testCase.verifyError(@() grRuleToDNF(rules{k}), 'RAVEN:badGrRule', rules{k});
            end
        end

        function grRuleToDNFSimpleCases(testCase)
            testCase.verifyEqual(grRuleToDNF(''), {});
            testCase.verifyEqual(grRuleToDNF('G1'), {{'G1'}});
            testCase.verifyEqual(grRuleToDNF('(G1 and G2) or G3'), {{'G1','G2'},{'G3'}});
        end

        function grRuleToStringRoundTrips(testCase)
            rules = {'(G1 and G2) or G3', 'G1', 'G1 and G2', 'G1 or G2'};
            for k = 1:numel(rules)
                testCase.verifyEqual(grRuleToString(parseGrRule(rules{k})), rules{k});
            end
            testCase.verifyEqual(grRuleToString(parseGrRule('')), '');
        end


        function convertCharArrayFromStringArray(testCase)
            testCase.verifyEqual(convertCharArray(["R1","R10"]), {'R1','R10'});
            testCase.verifyEqual(convertCharArray({"R1";'R10'}), {'R1';'R10'});
        end

        function extendModelFieldsExtendsAllFields(testCase)
            % Every registry field gets a copy of entry 2 and an entry with the
            % default value, and the other entity types are left alone.
            m = registryModel();
            reg = ravenModelFields();
            for type = {'rxn','met','gene','comp'}
                r = extendModelFields(m, type{1}, [2 0]);
                for i = 1:numel(reg)
                    old = m.(reg(i).name); new = r.(reg(i).name);
                    if ~strcmp(reg(i).type, type{1})
                        testCase.verifyEqual(new, old, reg(i).name);
                        continue
                    end
                    testCase.verifySize(new, [numel(old)+2 1], reg(i).name);
                    testCase.verifyEqual(new(1:end-1), old([1:end 2]), reg(i).name);
                    if iscell(new)
                        testCase.verifyEmpty(new{end}, reg(i).name);
                    else
                        testCase.verifyEqual(double(new(end)), double(reg(i).default), reg(i).name);
                    end
                end
            end
        end

        function extendModelFieldsExtendsMatrices(testCase)
            m = registryModel();
            r = extendModelFields(m, 'rxn', [3;0;1]);
            testCase.verifyEqual(full(r.S), [full(m.S) full(m.S(:,3)) zeros(4,1) full(m.S(:,1))]);
            testCase.verifyEqual(full(r.rxnGeneMat), [full(m.rxnGeneMat);full(m.rxnGeneMat(3,:));0 0;full(m.rxnGeneMat(1,:))]);
            testCase.verifyEqual(r.b, m.b);
            r = extendModelFields(m, 'met', [0;4]);
            testCase.verifyEqual(full(r.S), [full(m.S);zeros(1,3);full(m.S(4,:))]);
            testCase.verifyEqual(r.b, [m.b;0 0;m.b(4,:)]);
            r = extendModelFields(m, 'gene', 2);
            testCase.verifyEqual(full(r.rxnGeneMat), full(m.rxnGeneMat(:,[1 2 2])));
        end

        function extendModelFieldsOnOneReactionModel(testCase)
            % A field with one element takes the orientation of the index, so
            % the new entries must be forced into a column.
            m = struct('rxns',{{'R1'}},'mets',{{'A';'B'}},'S',sparse([-1;1]),'lb',0,'ub',10,'rev',0,'c',1);
            r = extendModelFields(m, 'rxn', [1 1 0]);
            testCase.verifyEqual(r.rxns, {'R1';'R1';'R1';''});
            testCase.verifyEqual(r.ub, [10;10;10;1000]);
            testCase.verifyEqual(full(r.S), [-1 -1 -1 0;1 1 1 0]);
            testCase.verifyFalse(isfield(r, 'rxnNames'));
        end

        function extendModelFieldsRefusesWrongInput(testCase)
            m = registryModel();
            testCase.verifyError(@() extendModelFields(m, 'rxns', 1), 'RAVEN:badInput');
            for bad = {4, -1, 1.5}
                testCase.verifyError(@() extendModelFields(m, 'rxn', bad{1}), 'RAVEN:badInput');
            end
            testCase.verifyEqual(extendModelFields(m, 'rxn', []), m);
        end

        function mapRuleGenesReplacesWholeGenesOnce(testCase)
            % Ids that are part of one another or have regular expression
            % characters, and a new id that equals another old one.
            rules = {'(G1 and G1.2) or  G12'; ''; 'G2 or G1'};
            testCase.verifyEqual(mapRuleGenes(rules, {'G1','G2'}, {'G2','X'}), ...
                {'(G2 and G1.2) or  G12'; ''; 'X or G2'});
        end
    end
end

function m=registryModel()
% Model with all fields of the registry: 3 reactions, 4 metabolites, 2 genes and
% 2 compartments
m=struct();
sizes=struct('rxn',3,'met',4,'gene',2,'comp',2);
reg=ravenModelFields();
for i=1:numel(reg)
    n=sizes.(reg(i).type);
    if ischar(reg(i).default)
        m.(reg(i).name)=arrayfun(@(k) sprintf('%s%d',reg(i).name,k),(1:n)','UniformOutput',false);
    elseif iscell(reg(i).default)
        m.(reg(i).name)=arrayfun(@(k) struct('name',{{'id'}},'value',{{num2str(k)}}),(1:n)','UniformOutput',false);
    elseif islogical(reg(i).default)
        m.(reg(i).name)=mod((1:n)',2)==1;
    else
        m.(reg(i).name)=(1:n)';
    end
end
m.S=sparse([-1 0 2;1 -1 0;0 1 -2;0 0 3]);
m.rxnGeneMat=sparse([1 0;0 1;1 1]);
m.b=[0 0;0 1;0 2;0 3];
end
