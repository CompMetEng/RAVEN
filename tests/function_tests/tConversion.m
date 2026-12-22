classdef tConversion < RavenTestCase
% tConversion  Tests for the model format-conversion functions in conversion/.

    methods (Test)

        function identifierPrefixRoundTrip(testCase)
            % Adding then removing SBML identifier prefixes is the identity.
            [mp, ~] = addIdentifierPrefix(testCase.model);
            [mr, ~] = removeIdentifierPrefix(mp);
            testCase.verifyEqual(mr.rxns, testCase.model.rxns);
            testCase.verifyEqual(mr.mets, testCase.model.mets);
            testCase.verifyEqual(mr.genes, testCase.model.genes);
        end

        function identifierPrefixKeepsGenesWithPunctuationWhole(testCase)
            % A gene id with "-", "." or ":" gets one prefix in grRules, the
            % same one it gets in model.genes, so the two still match.
            m = testCase.model;
            m.genes = [m.genes; {'5-HT1A'; 'b2:1'}];
            m.grRules{1} = '5-HT1A and (b2:1 or 5-HT1A)';
            [mp, ~] = addIdentifierPrefix(m, 'fields', {'genes'});
            testCase.verifyEqual(mp.grRules{1}, 'G_5-HT1A and (G_b2:1 or G_5-HT1A)');
            testCase.verifyTrue(all(ismember(getGenesFromGrRules(mp.grRules(1)), mp.genes)));
        end

        function removeIdentifierPrefixSkipsMissingFields(testCase)
            % A model missing an optional field (genes, metNames, rxnNames,
            % id) must not make the default field list throw; it should
            % just be skipped.
            m = rmfield(testCase.model, {'genes','metNames','rxnNames','id'});
            m.rxns = strcat('R_', m.rxns);
            m2 = removeIdentifierPrefix(m);
            testCase.verifyFalse(any(startsWith(m2.rxns, 'R_')));
        end

        function ravenCobraWrapperMarksCobra(testCase)
            cobra = ravenCobraWrapper(testCase.model);
            testCase.verifyTrue(isfield(cobra, 'rules'));   % COBRA-only field
        end

        function ravenCobraWrapperRoundTrip(testCase)
            cobra = ravenCobraWrapper(testCase.model);
            back = ravenCobraWrapper(cobra);
            testCase.verifyEqual(back.rxns, testCase.model.rxns);
            testCase.verifyNumElements(back.mets, numel(testCase.model.mets));
            testCase.verifyEqual(size(back.S), size(testCase.model.S));
        end

        function ravenCobraWrapperGeneFieldsUseGeneMiriams(testCase)
            % Gene annotation fields must come from geneMiriams, not from
            % whatever extractMiriam last returned for metMiriams.
            m = testCase.model;
            m.metMiriams = cell(numel(m.mets),1);
            m.metMiriams{1}.name  = {'hmdb'};
            m.metMiriams{1}.value = {'HMDB00001'};
            m.geneMiriams = cell(numel(m.genes),1);
            m.geneMiriams{1}.name  = {'ncbigene'};
            m.geneMiriams{1}.value = {'12345'};
            evalc('newModel = ravenCobraWrapper(m);');
            testCase.verifyEqual(numel(newModel.geneEntrezID), numel(newModel.genes));
            testCase.verifyEqual(newModel.geneEntrezID{1}, '12345');
        end

        function ravenCobraWrapperEscapesRegexGeneNames(testCase)
            % A gene id containing a regex metacharacter ('.') must be
            % matched literally in grRules, not as a wildcard that could
            % also match an unrelated gene id (e.g. 'G.1' vs 'GX1').
            m = testCase.model;
            m.genes{1} = 'G.1';
            m.genes{2} = 'GX1';
            m.grRules{3} = 'GX1';
            evalc('cobra = ravenCobraWrapper(m);');
            testCase.verifyEqual(cobra.rules{3}, 'x(2)');
        end

        function standardizeFieldOrderPreservesFields(testCase)
            m2 = standardizeModelFieldOrder(testCase.model);
            testCase.verifyEqual(sort(fieldnames(m2)), sort(fieldnames(testCase.model)));
        end

        function standardizeFieldOrderIsIdempotent(testCase)
            m2 = standardizeModelFieldOrder(testCase.model);
            m3 = standardizeModelFieldOrder(m2);
            testCase.verifyEqual(fieldnames(m3), fieldnames(m2));
        end


        function ravenCobraWrapperRoundTripKeepsGrRules(testCase)
            % A rule with a complex and an isozyme keeps its brackets, and a gene
            % in brackets is found.
            m = conversionSmallModel();
            m.grRules{3} = '(G1)';
            evalc('cobra = ravenCobraWrapper(m);');
            testCase.verifyEqual(string(cobra.rules), [""; "(x(1) & x(2)) | x(3)"; "(x(1))"; ""]);
            evalc('back = ravenCobraWrapper(cobra);');
            testCase.verifyEqual(string(back.grRules), [""; "(G1 and G2) or G3"; "G1"; ""]);
        end

        function ravenCobraWrapperReadsCobraRuleForms(testCase)
            % Outer brackets, spaces and gene numbers that start with each other.
            evalc('cobra = ravenCobraWrapper(conversionSmallModel());');
            cobra.genes = strcat('g', string(1:12)');
            cobra.genes = cellstr(cobra.genes);
            cobra.rules = {''; '( x(1) & x(12) ) | ( x(2) & x(3) )'; '( x(1) | x(2) )'; 'x(12)'};
            cobra.rxnGeneMat = sparse(4, 12);
            evalc('back = ravenCobraWrapper(cobra);');
            testCase.verifyEqual(string(back.grRules), [""; "(g1 and g12) or (g2 and g3)"; "g1 or g2"; "g12"]);
        end

        function ravenCobraWrapperRemovesEcPrefix(testCase)
            evalc('cobra = ravenCobraWrapper(conversionSmallModel());');
            cobra.rxnECNumbers = {''; 'EC:1.1.1.1'; 'EC 1.1.1.2;EC:1.1.1.3'; '1.1.1.4'};
            evalc('back = ravenCobraWrapper(cobra);');
            testCase.verifyEqual(string(back.eccodes), [""; "1.1.1.1"; "1.1.1.2;1.1.1.3"; "1.1.1.4"]);
        end

        function ravenCobraWrapperKeepsSeveralIdentifiers(testCase)
            m = conversionSmallModel();
            m.metMiriams = {struct('name',{{'chebi';'kegg.compound';'kegg.compound';'kegg.glycan'}}, ...
                'value',{{'CHEBI:4167';'C00031';'C00221';'G10545'}}); []};
            m.rxnMiriams = cell(4,1);
            m.rxnMiriams{2} = struct('name',{{'pubmed'}},'value',{{'123'}});
            m.rxnReferences = {'Smith 2010; Jones 2011'; 'Doe 2012'; ''; ''};
            evalc('cobra = ravenCobraWrapper(m);');
            evalc('back = ravenCobraWrapper(cobra);');
            [~, order] = sort(back.metMiriams{1}.value);
            testCase.verifyEqual(back.metMiriams{1}.value(order), {'C00031';'C00221';'CHEBI:4167';'G10545'});
            testCase.verifyEqual(back.metMiriams{1}.name(order), {'kegg.compound';'kegg.compound';'chebi';'kegg.glycan'});
            testCase.verifyEmpty(back.metMiriams{2});
            testCase.verifyEqual(string(back.rxnReferences), string(m.rxnReferences));
            testCase.verifyEqual(back.rxnMiriams{2}.value, {'123'});
        end

        function ravenCobraWrapperConvertsLimitsAndDirection(testCase)
            % b with csense are the two columns of b in RAVEN, and a minimised
            % objective gets the opposite sign.
            m = conversionSmallModel();
            evalc('cobra = ravenCobraWrapper(m);');
            testCase.verifyEqual(cobra.osenseStr, 'max');
            cobra.osenseStr = 'min';
            cobra.b = [2; 1];
            cobra.csense = ['G'; 'L'];
            evalc('back = ravenCobraWrapper(cobra);');
            testCase.verifyEqual(back.b, [2 Inf; -Inf 1]);
            testCase.verifyEqual(full(back.c), [0; 0; 0; -1]);
            evalc('again = ravenCobraWrapper(back);');
            testCase.verifyEqual(again.b, cobra.b);
            testCase.verifyEqual(again.csense, cobra.csense);
            back.b = [0 5; 0 0];
            testCase.verifyError(@() ravenCobraWrapper(back), 'RAVEN:badInput');
        end

        function ravenCobraWrapperReadsMinimalCobraStructure(testCase)
            % metNames, compNames, modelID and modelName are optional in COBRA. The
            % result can be written, which needs an id and a name.
            evalc('cobra = ravenCobraWrapper(conversionSmallModel());');
            cobra = rmfield(cobra, {'metNames','compNames','modelID','modelName'});
            f = [tempname '.yml'];
            testCase.addTeardown(@() delete(f));
            evalc('writeYAMLmodel(cobra, f);');
            evalc('m = readYAMLmodel(f);');
            testCase.verifyEqual(m.metNames, m.mets);
            testCase.verifyEqual(m.id, 'blankID');
            testCase.verifyEqual(m.name, 'blankName');
        end

        function ravenCobraWrapperHandlesNamesAndInchisLiterally(testCase)
            % A compartment name with brackets is removed from the metabolite names,
            % and an InChI that has its prefix does not get a second one.
            m = conversionSmallModel();
            m.compNames = {'Golgi (cis)'};
            m.inchis = {'InChI=1S/H2O/h1H2'; '1S/CO2/c2-1-3'};
            evalc('cobra = ravenCobraWrapper(m);');
            testCase.verifyEqual(cobra.metInChIString, {'InChI=1S/H2O/h1H2'; 'InChI=1S/CO2/c2-1-3'});
            evalc('back = ravenCobraWrapper(cobra);');
            testCase.verifyEqual(back.metNames, m.metNames);
        end
    end
end

function m=conversionSmallModel()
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
