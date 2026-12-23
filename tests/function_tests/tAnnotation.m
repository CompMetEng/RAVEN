classdef tAnnotation < RavenTestCase
% tAnnotation  Tests for the annotation/metadata functions in annotation/.

    methods (Test)

        function editMiriamAddsAnnotation(testCase)
            m2 = editMiriam(testCase.model, 'met', 1, 'bigg.metabolite', 'testval', 'add');
            testCase.verifyClass(m2, 'struct');
            testCase.verifyEqual(numel(m2.mets), numel(testCase.model.mets));
        end

        function editMiriamRemovesAnnotation(testCase)
            m2 = editMiriam(testCase.model, 'met', 1, 'bigg.metabolite', 'testval', 'add');
            m3 = editMiriam(m2, 'met', 1, 'bigg.metabolite', '', 'remove');
            testCase.verifyClass(m3, 'struct');
            [~, names] = extractMiriam(m3.metMiriams(1));
            testCase.verifyFalse(any(strcmp('bigg.metabolite', names)));
        end

        function extractMiriamReturnsNames(testCase)
            [miriams, names] = extractMiriam(testCase.model.metMiriams); %#ok<ASGLU>
            testCase.verifyNotEmpty(names);
        end

        function assignSBOtermsRuns(testCase)
            evalc('m2 = assignSBOterms(testCase.model);');
            testCase.verifyClass(m2, 'struct');
        end

        function assignSBOtermsAnnotatesGenes(testCase)
            evalc('m2 = assignSBOterms(testCase.model);');
            geneSBO = extractMiriam(m2.geneMiriams, 'sbo');
            testCase.verifyEqual(numel(geneSBO), numel(m2.genes));
            testCase.verifyTrue(all(strcmp(geneSBO, 'SBO:0000243')));
        end

        function assignSBOtermsKeepsExistingGeneSBO(testCase)
            m = testCase.model;
            m.geneMiriams = cell(numel(m.genes), 1);
            m = editMiriam(m, 'gene', 1, 'sbo', {'SBO:0000000'}, 'replace');
            m2 = assignSBOterms(m);
            geneSBO = extractMiriam(m2.geneMiriams, 'sbo');
            testCase.verifyEqual(geneSBO{1}, 'SBO:0000000');
            testCase.verifyEqual(geneSBO{2}, 'SBO:0000243');
        end

        function assignSBOtermsCanSkipGenes(testCase)
            m2 = assignSBOterms(testCase.model, struct('assignGenes', false));
            testCase.verifyFalse(isfield(m2, 'geneMiriams') && ...
                any(~cellfun(@isempty, extractMiriam(m2.geneMiriams, 'sbo'))));
        end

        function deltaGRoundTrip(testCase)
            m = testCase.model;
            m.metDeltaG = (1:numel(m.mets))';
            m.rxnDeltaG = (1:numel(m.rxns))';
            base = testCase.model;
            for ext = {'.tsv','.csv'}
                metFile = [tempname ext{1}];
                rxnFile = [tempname ext{1}];
                testCase.addTeardown(@() delete(metFile));
                testCase.addTeardown(@() delete(rxnFile));
                evalc('saveDeltaG(m, metFile, rxnFile);');
                evalc('m2 = loadDeltaG(base, metFile, rxnFile);');
                testCase.verifyEqual(m2.metDeltaG, m.metDeltaG, 'AbsTol', 1e-6);
                testCase.verifyEqual(m2.rxnDeltaG, m.rxnDeltaG, 'AbsTol', 1e-6);
            end
        end

        function saveDeltaGWritesTabsAndHeader(testCase)
            % The default is tab-delimited with the header id, deltaG.
            m = testCase.model;
            m.metDeltaG = (1:numel(m.mets))';
            metFile = [tempname '.tsv'];
            testCase.addTeardown(@() delete(metFile));
            evalc('saveDeltaG(m, ''metFile'', metFile);');
            lines = readlines(metFile);
            testCase.verifyEqual(char(lines(1)), ['id' char(9) 'deltaG']);
            testCase.verifyEqual(char(lines(2)), [m.mets{1} char(9) '1']);
        end

        function loadDeltaGStoresValuesLiterally(testCase)
            % No filtering of any kind: every matched value, including
            % yeast-GEM's own "no measurement" placeholder (10000000.0), is
            % stored exactly as the file states it.
            m = testCase.model;
            metFile = [tempname '.tsv'];
            testCase.addTeardown(@() delete(metFile));
            fid = fopen(metFile, 'w');
            fprintf(fid, 'id\tdeltaG\n%s\t-42.5\n%s\t10000000.0\n', m.mets{1}, m.mets{2});
            fclose(fid);
            evalc('md = loadDeltaG(m, ''metFile'', metFile);');
            testCase.verifyEqual(md.metDeltaG(1), -42.5, 'AbsTol', 1e-9);
            testCase.verifyEqual(md.metDeltaG(2), 1e7, 'AbsTol', 1e-3);
        end

        function loadDeltaGReadsCsv(testCase)
            m = testCase.model;
            metFile = [tempname '.csv'];
            testCase.addTeardown(@() delete(metFile));
            fid = fopen(metFile, 'w');
            fprintf(fid, 'Var1,Var2\n%s,-42.5\n', m.mets{1});
            fclose(fid);
            evalc('md = loadDeltaG(m, ''metFile'', metFile);');
            testCase.verifyEqual(md.metDeltaG(1), -42.5, 'AbsTol', 1e-9);
        end


        function editMiriamCreatesFieldForAllReactions(testCase)
            % Only one reaction is edited, but the new field has one entry per
            % reaction of the model.
            m = testCase.model;
            if isfield(m, 'rxnMiriams')
                m = rmfield(m, 'rxnMiriams');
            end
            m = editMiriam(m, 'rxn', m.rxns(2), 'kegg.reaction', 'R00200', 'replace');
            testCase.verifySize(m.rxnMiriams, [numel(m.rxns) 1]);
            testCase.verifyEqual(m.rxnMiriams{2}.value, {'R00200'});
            testCase.verifyTrue(all(cellfun(@isempty, m.rxnMiriams([1 3:end]))));
        end

        function editMiriamAddsToSeveralIdentifiers(testCase)
            % The objects have two, one and no identifier; the new ones are a row.
            m = testCase.model;
            m.rxnMiriams = cell(numel(m.rxns), 1);
            m.rxnMiriams{1} = struct('name',{{'pubmed';'pubmed'}},'value',{{'111';'222'}});
            m.rxnMiriams{2} = struct('name',{{'pubmed'}},'value',{{'111'}});
            m = editMiriam(m, 'rxn', m.rxns(1:3), 'pubmed', {'333','111','444'}, 'add');
            testCase.verifyEqual(m.rxnMiriams{1}.value, {'111';'222';'333'});
            testCase.verifyEqual(m.rxnMiriams{2}.value, {'111'});
            testCase.verifyEqual(m.rxnMiriams{3}.value, {'444'});
        end

        function extractMiriamJoinsAndSelectsNames(testCase)
            % One column per name in the requested order, '; ' between several
            % identifiers, and an empty entry for the rest.
            miriams = {struct('name',{{'b';'a';'b'}},'value',{{'1';'2';'3'}}); []; ...
                struct('name',{{'a'}},'value',{{''}})};
            [values, names] = extractMiriam(miriams);
            testCase.verifyEqual(names, {'';'a';'b'});
            testCase.verifyEqual(cellfun(@isempty, values), logical([1 0 0; 1 1 1; 1 1 1]));
            testCase.verifyEqual(values(1,2:3), {'2','1; 3'});
            values = extractMiriam(miriams, {'b','c','a'});
            testCase.verifyEqual(values{1,1}, '1; 3');
            testCase.verifyEqual(values{1,3}, '2');
            testCase.verifyTrue(all(cellfun(@isempty, values(:,2))));
        end

        function loadDeltaGReadsNumericIdentifiers(testCase)
            % Identifiers that look like numbers are matched as text.
            m.mets = {'001'; '1002'};
            m.rxns = {'r1'};
            f = [tempname '.tsv'];
            testCase.addTeardown(@() delete(f));
            fid = fopen(f, 'w');
            fprintf(fid, 'id\tdeltaG\n1002\t-2.5\n001\t7\n');
            fclose(fid);
            evalc('m2 = loadDeltaG(m, ''metFile'', f);');
            testCase.verifyEqual(m2.metDeltaG, [7; -2.5]);
        end
    end
end
