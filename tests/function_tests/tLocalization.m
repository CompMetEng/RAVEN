classdef tLocalization < RavenTestCase
% tLocalization  Tests for the subcellular-localization score parsers in localization/.
%
%   Exercises parseScores for each supported source (DeepLoc 2, MULocDeep, the COMPARTMENTS
%   database and UniProt) plus defaultCompartmentMap, using small fixture files written to a
%   temporary location. No external predictor or network access is needed.

    methods (Test)

        function deeploc(testCase)
            f = i_tmp(testCase, '.csv');
            writelines([
                "Protein_ID,Localizations,Signals,Cytoplasm,Nucleus,Mitochondrion"
                "G1,Cytoplasm,,0.8,0.1,0.05"
                "G2,Mitochondrion,SP,0.05,0.15,0.9"], f);
            GSS = parseScores(f, 'predictor', 'deeploc');
            testCase.verifyEqual(sort(string(GSS.compartments(:)')), ...
                ["Cytoplasm" "Mitochondrion" "Nucleus"]);
            testCase.verifyEqual(i_score(GSS,'G1','Cytoplasm'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'G2','Mitochondrion'), 1, 'AbsTol', 1e-9);
        end

        function deeplocWithCompartmentMap(testCase)
            f = i_tmp(testCase, '.csv');
            writelines([
                "Protein_ID,Localizations,Signals,Cytoplasm,Nucleus,Mitochondrion,Plastid"
                "G1,Cytoplasm,,0.8,0.1,0.05,0.4"], f);
            GSS = parseScores(f, 'predictor', 'deeploc', 'compartmentMap', defaultCompartmentMap());
            % labels mapped to model ids; Plastid (no fungal equivalent) dropped
            testCase.verifyEqual(sort(string(GSS.compartments(:)')), ["c" "m" "n"]);
            testCase.verifyEqual(i_score(GSS,'G1','c'), 1, 'AbsTol', 1e-9);
        end

        function mulocdeep(testCase)
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['protein' t 'Cytoplasm' t 'Mitochondrion' t 'Peroxisome'])
                string(['G1' t '0.2' t '0.7' t '0.1'])
                string(['G2' t '0.9' t '0.05' t '0.05'])], f);
            GSS = parseScores(f, 'predictor', 'mulocdeep', 'compartmentMap', defaultCompartmentMap());
            testCase.verifyEqual(sort(string(GSS.compartments(:)')), ["c" "m" "p"]);
            testCase.verifyEqual(i_score(GSS,'G1','m'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'G2','c'), 1, 'AbsTol', 1e-9);
        end

        function compartments(testCase)
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['YGL001C' t 'ERG26' t 'GO:0005739' t 'Mitochondrion' t '4.5'])
                string(['YGL001C' t 'ERG26' t 'GO:0005829' t 'Cytosol'       t '2.0'])
                string(['YGL002W' t 'ABC1'  t 'GO:0005777' t 'Peroxisome'    t '3.0'])
                string(['YGL002W' t 'ABC1'  t 'GO:0099999' t 'Plastid'       t '5.0'])], f);
            GSS = parseScores(f, 'predictor', 'compartments', ...
                              'compartmentMap', defaultCompartmentMap());
            testCase.verifyEqual(sort(string(GSS.compartments(:)')), ["c" "m" "p"]);
            testCase.verifyEqual(i_score(GSS,'YGL001C','m'), 1, 'AbsTol', 1e-9);          % 4.5 → 1
            testCase.verifyEqual(i_score(GSS,'YGL001C','c'), 2.0/4.5, 'AbsTol', 1e-9);
            % minConfidence drops the weak cytosol annotation
            GSS2 = parseScores(f, 'predictor', 'compartments', ...
                               'compartmentMap', defaultCompartmentMap(), 'minConfidence', 3.0);
            testCase.verifyFalse(any(strcmp(GSS2.compartments,'c')));
        end

        function compartmentsTextMiningReadsTheConfidence(testCase)
            % The text-mining channel has a web address in the last column
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['YGL001C' t 'ERG26' t 'GO:0005739' t 'Mitochondrion' t '6.1' t '3.0' t 'https://example.org/a'])
                string(['YGL001C' t 'ERG26' t 'GO:0005829' t 'Cytosol'       t '4.2' t '1.5' t 'https://example.org/b'])], f);
            GSS = parseScores(f, 'predictor', 'compartments', 'compartmentMap', defaultCompartmentMap());
            testCase.verifyEqual(i_score(GSS,'YGL001C','m'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'YGL001C','c'), 0.5, 'AbsTol', 1e-9);
        end

        function compartmentMapOfASource(testCase)
            map = defaultCompartmentMap('compartments');
            testCase.verifyFalse(isKey(map, 'cytoplasm'));
            testCase.verifyEqual(map('cytosol'), 'c');
            testCase.verifyEqual(keys(defaultCompartmentMap('default')), keys(defaultCompartmentMap()));
            testCase.verifyError(@() defaultCompartmentMap('other'), 'RAVEN:badInput');
        end

        function uniprot(testCase)
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['Entry' t 'Gene Names (primary)' t 'Gene Names (ordered locus)' t ...
                        'Subcellular location [CC]'])
                string(['P00890' t 'CIT1' t 'YNR001C' t ...
                        'SUBCELLULAR LOCATION: Mitochondrion matrix {ECO:1}.'])
                string(['P12345' t 'GENEX' t 'YAL001C' t ...
                        'SUBCELLULAR LOCATION: Cytoplasm. Nucleus {ECO:2}. ' ...
                        'Note=Shuttles to the mitochondrion under stress.'])], f);
            GSS = parseScores(f, 'predictor', 'uniprot', 'idColumn', 'Gene Names (ordered locus)');
            testCase.verifyEqual(i_score(GSS,'YNR001C','m'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'YAL001C','c'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'YAL001C','n'), 1, 'AbsTol', 1e-9);
            % the "mitochondrion" mention inside Note=… is ignored
            testCase.verifyEqual(i_score(GSS,'YAL001C','m'), 0, 'AbsTol', 1e-9);
        end

        function uniprotWholeWordMatch(testCase)
            % 'Cytoplasmic vesicle' must NOT be mis-read as cytosol ('c') via substring match
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['Entry' t 'Subcellular location [CC]'])
                string(['YAA' t 'SUBCELLULAR LOCATION: Cytoplasmic vesicle.'])
                string(['YBB' t 'SUBCELLULAR LOCATION: Cytoplasm.'])], f);
            GSS = parseScores(f, 'predictor', 'uniprot');
            testCase.verifyEqual(i_score(GSS,'YBB','c'), 1, 'AbsTol', 1e-9);
            testCase.verifyFalse(any(strcmp(GSS.genes,'YAA')));   % no real location -> dropped
        end

        function uniprotMultiIsoformNote(testCase)
            % a Note= between isoform blocks must not swallow the later isoform's location
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['Entry' t 'Subcellular location [CC]'])
                string(['YCC' t 'SUBCELLULAR LOCATION: [Isoform 1]: Mitochondrion {ECO:1}. ' ...
                        'Note=Regulated under stress. [Isoform 2]: Cytoplasm {ECO:2}.'])], f);
            GSS = parseScores(f, 'predictor', 'uniprot');
            testCase.verifyEqual(i_score(GSS,'YCC','m'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'YCC','c'), 1, 'AbsTol', 1e-9);   % isoform 2 kept
        end

        function wolfRemoved(testCase)
            f = i_tmp(testCase, '.txt');
            writelines("anything", f);
            testCase.verifyError(@() parseScores(f, 'predictor', 'wolf'), 'RAVEN:badInput');
        end


        function uniprotSplitsSeveralLocusNames(testCase)
            % E. coli entries have two ordered locus names in one cell.
            f = i_tmp(testCase, '.tsv');
            t = char(9);
            writelines([
                string(['Gene Names (ordered locus)' t 'Subcellular location [CC]'])
                string(['b0720 JW0710' t 'SUBCELLULAR LOCATION: Cytoplasm.'])
                string(['b0114' t 'SUBCELLULAR LOCATION: Cell membrane.'])], f);
            GSS = parseScores(f, 'predictor', 'uniprot');
            testCase.verifyEqual(sort(GSS.genes), {'JW0710'; 'b0114'; 'b0720'});
            testCase.verifyEqual(i_score(GSS,'b0720','c'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'JW0710','c'), 1, 'AbsTol', 1e-9);
            testCase.verifyEqual(i_score(GSS,'b0114','c'), 0, 'AbsTol', 1e-9);
        end

        function predictLocalizationAgreesWithItsModelAndScores(testCase)
            % The reactions of a gene are in the compartment that geneLocalization gives,
            % and the last scores are those of the returned solution: the gene scores, and
            % the cost of one per transport reaction.
            [model, GSS] = i_cycles();
            for seed = 1:8
                rng(seed);
                evalc('[o, gl, ~, sc] = predictLocalization(model, GSS, ''c'', ''transportCost'', 0.1, ''maxTime'', 0.02);');
                [~, g] = ismember(gl.genes, GSS.genes);
                [~, c] = ismember(gl.comps, GSS.compartments);
                suffix = {''; '_m'};
                testCase.verifyTrue(all(ismember(strcat(model.rxns(g), suffix(c)), o.rxns)));
                geneScore = sum(GSS.scores(sub2ind(size(GSS.scores), g, c)));
                cost = 0.1*sum(startsWith(o.rxns, 'transport'));
                testCase.verifyEqual(sc.geneScore(end), geneScore, 'AbsTol', 1e-9);
                testCase.verifyEqual(sc.transCost(end), cost, 'AbsTol', 1e-9);
                testCase.verifyEqual(sc.totScore(end), geneScore-cost, 'AbsTol', 1e-9);
            end
        end

        function predictLocalizationKeepsComplexesTogether(testCase)
            % The subunits of "a and b" prefer different compartments but move together,
            % and both stay genes of the model.
            model = struct('id','t','name','t');
            model.rxns = {'R1';'R2';'R3'}; model.rxnNames = model.rxns;
            model.mets = {'A_c';'B_c';'C_c'}; model.metNames = {'A';'B';'C'};
            model.comps = {'c'}; model.compNames = {'cytosol'}; model.metComps = [1;1;1];
            model.S = sparse([-1 0 1;1 -1 0;0 1 -1]);
            model.lb = zeros(3,1); model.ub = 1000*ones(3,1);
            model.rev = zeros(3,1); model.c = zeros(3,1); model.b = zeros(3,1);
            model.genes = {'a';'b';'g2';'g3'}; model.grRules = {'a and b';'g2';'g3'};
            model.rxnGeneMat = sparse([1 1 0 0;0 0 1 0;0 0 0 1]);
            GSS = struct('genes',{model.genes},'compartments',{{'c';'m'}},'scores',[0 1;1 0;0.5 1;1 0.5]);
            for seed = 1:3
                rng(seed);
                evalc('[o, gl] = predictLocalization(model, GSS, ''c'', ''maxTime'', 0.01);');
                testCase.verifyEqual(gl.comps(strcmp(gl.genes, 'a')), gl.comps(strcmp(gl.genes, 'b')));
            end
            testCase.verifyEqual(o.genes, model.genes);
        end

        function predictLocalizationKeepsAllFieldsInStep(testCase)
            % Fields of other functions follow the reactions, metabolites, genes and
            % compartments, also with a reaction without gene.
            [model, GSS] = i_cycles();
            model.grRules{6} = ''; model.rxnGeneMat(6, :) = 0;
            model.spontaneous = [false(5, 1); true]; model.rxnScores = (1:6)';
            model.metNotes = strcat('note ', model.metNames); model.compMiriams = {[]};
            model.geneFrom = strcat('from ', model.genes);
            rng(1);
            evalc('o = predictLocalization(model, GSS, ''c'', ''maxTime'', 0.02);');
            testCase.verifyEqual(numel(o.spontaneous), numel(o.rxns));
            isR6 = startsWith(o.rxns, 'R6');
            testCase.verifyEqual(o.rxnScores(isR6), 6);
            testCase.verifyEqual(o.spontaneous, isR6);
            testCase.verifyEqual(o.metNotes, strcat('note ', o.metNames));
            testCase.verifyEqual(o.genes, model.genes(1:5));
            testCase.verifyEqual(o.geneFrom, model.geneFrom(1:5));
            testCase.verifyEqual(numel(o.compMiriams), numel(o.comps));
        end

        function predictLocalizationTransportCostOfMergedCompartments(testCase)
            % The kept copies (A_c, B_c and C_c) cost 0.1, the others 100.
            model = struct();
            model.id = 't'; model.name = 't'; model.comps = {'c'; 'm'}; model.compNames = {'cytosol'; 'mitochondrion'};
            model.mets = {'A_c'; 'A_m'; 'B_c'; 'B_m'; 'C_c'; 'C_m'}; model.metNames = {'A'; 'A'; 'B'; 'B'; 'C'; 'C'};
            model.metComps = [1; 2; 1; 2; 1; 2]; model.b = zeros(6, 1);
            model.rxns = {'R1'; 'R2'; 'R3'}; model.rxnNames = model.rxns;
            model.S = sparse([-1 0 1; 0 0 0; 1 0 0; 0 -1 0; 0 0 -1; 0 1 0]);
            model.lb = zeros(3, 1); model.ub = 1000*ones(3, 1); model.rev = zeros(3, 1); model.c = zeros(3, 1);
            model.genes = {'g1'; 'g2'; 'g3'}; model.grRules = model.genes; model.rxnGeneMat = speye(3);
            GSS.genes = model.genes; GSS.compartments = {'c'; 'm'}; GSS.scores = [0 1; 1 0; 1 0];
            rng(1);
            evalc('[o, ~, ~, sc] = predictLocalization(model, GSS, ''c'', ''transportCost'', [0.1; 100; 0.1; 100; 0.1; 100], ''maxTime'', 0.03);');
            testCase.verifyEqual(sc.transCost(end), 0.1*sum(startsWith(o.rxns, 'transport')), 'AbsTol', 1e-9);
            testCase.verifyLessThan(max(sc.transCost), 1);
        end
    end
end

% ------------------------------------------------------------------------- helpers

function f = i_tmp(testCase, ext)
f = [tempname ext];
testCase.addTeardown(@() i_delete(f));
end

function i_delete(f)
if isfile(f); delete(f); end
end

function s = i_score(GSS, gene, comp)
gi = strcmp(GSS.genes, gene);
ci = strcmp(GSS.compartments, comp);
if ~any(gi) || ~any(ci)
    s = 0;
else
    s = GSS.scores(gi, ci);
end
end

function [model, GSS] = i_cycles()
% Two connected cycles, A-B-C-A and C-D-E-A, with one gene per reaction.
model = struct();
model.id = 't'; model.name = 't'; model.comps = {'c'}; model.compNames = {'cytosol'};
model.mets = {'A_c'; 'B_c'; 'C_c'; 'D_c'; 'E_c'}; model.metNames = {'A'; 'B'; 'C'; 'D'; 'E'};
model.metComps = ones(5, 1); model.b = zeros(5, 1);
model.rxns = compose('R%d', (1:6)'); model.rxnNames = model.rxns;
model.S = sparse([1 2 3 3 4 5, 2 3 1 4 5 1], [1:6 1:6], [-ones(1, 6) ones(1, 6)], 5, 6);
model.lb = zeros(6, 1); model.ub = 1000*ones(6, 1); model.rev = zeros(6, 1); model.c = zeros(6, 1);
model.genes = compose('g%d', (1:6)'); model.grRules = model.genes; model.rxnGeneMat = speye(6);
GSS.genes = model.genes; GSS.compartments = {'c'; 'm'};
GSS.scores = [0.2 1; 0.3 1; 1 0.2; 0.2 1; 1 0.1; 0.4 1];
end
