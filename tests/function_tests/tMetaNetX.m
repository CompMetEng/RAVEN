classdef tMetaNetX < RavenTestCase
% tMetaNetX  Tests for the functions that use MNXref (assignMetaNetXIDs and others).
%
%   The tests read a small synthetic reference in the format of MNXref, in
%   test_data/mnxref. Its MNXM and MNXR numbers are not those of MetaNetX.

    properties
        ref struct
        folder char
    end

    methods (TestClassSetup)
        function buildReference(testCase)
            testCase.folder = tempname;
            mkdir(testCase.folder);
            testCase.addTeardown(@() rmdir(testCase.folder, 's'));
            source = fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'mnxref');
            evalc('testCase.ref = loadMNXref(''version'', ''test'', ''sourceDir'', source, ''dataDir'', testCase.folder);');
        end
    end

    methods (Static)
        function model = smallModel()
            % name, formula, charge, KEGG id, MetaNetX id
            mets = {'H+','H',1,'C00080','MNXM1'; 'H2O','H2O',0,'C00001','WATER'; ...
                'ATP','C10H12N5O13P3',-4,'C00002','MNXM101'; 'ADP','C10H12N5O10P2',-3,'C00008',''; ...
                'phosphate','HO4P',-2,'C00009','MNXM901'; 'D-glucose','C6H12O6',0,'C00031','MNXM105'; ...
                'D-glucose 6-phosphate','C6H11O9P',-2,'C00092','MNXM999'; 'pyruvate','C3H3O3',-1,'C00022','MNXM108'; ...
                '(S)-lactate','C3H5O3',-1,'C00186',''; 'NAD(+)','C21H26N7O14P2',-1,'C00003',''; ...
                'NADH','C21H27N7O14P2',-2,'C00004',''; 'succinate','C4H2O4',-2,'C00042',''; ...
                'malate','C4H4O5',-2,'C00149',''; 'citrate','C6H5O7',-3,'C00158',''; ...
                'Gly','C2H5NO2',0,'C00037',''; 'unused compound','C2H6O',0,'C00469',''; ...
                'unknown','C50H50',0,'',''; 'D-glucose','C6H12O6',0,'C00031','MNXM105'};
            n = size(mets, 1);
            model.id = 'small';
            model.name = 'small model';
            model.mets = arrayfun(@(i) sprintf('s_%04d', i), (1:n)', 'UniformOutput', false);
            model.metNames = mets(:,1);
            model.metFormulas = mets(:,2);
            model.metCharges = cell2mat(mets(:,3));
            model.metComps = [ones(n-1,1); 2];
            model.comps = {'c'; 'e'};
            model.compNames = {'cytosol'; 'extracellular'};
            model.metMiriams = cell(n, 1);
            for i = 1:n
                pairs = {'kegg.compound', mets{i,4}; 'metanetx.chemical', mets{i,5}};
                pairs = pairs(~cellfun(@isempty, pairs(:,2)), :);
                if ~isempty(pairs)
                    model.metMiriams{i} = struct('name', {pairs(:,1)}, 'value', {pairs(:,2)});
                end
            end
            rxns = {'HEX', [3 6 4 7 1], [-1 -1 1 1 1], 'MNXR101'; 'LDH', [9 10 8 11 1], [-1 -1 1 1 1], 'MNXR901'; ...
                'GLCt', [18 6], [-1 1], ''; 'EX_glc', 18, -1, ''; 'biomass', [3 2], [-1 1], ''; ...
                'ATPM', [3 2 4 5 1], [-1 -1 1 1 1], 'MNXR999'; 'REST', [12 13 14 15 16 17], [-1 -1 -1 1 1 1], ''};
            m = size(rxns, 1);
            model.rxns = rxns(:,1);
            model.rxnNames = rxns(:,1);
            model.S = sparse(n, m);
            model.rxnMiriams = cell(m, 1);
            for i = 1:m
                model.S(rxns{i,2}, i) = rxns{i,3};
                if ~isempty(rxns{i,4})
                    model.rxnMiriams{i} = struct('name', {{'metanetx.reaction'}}, 'value', {rxns(i,4)});
                end
            end
            model.lb = -1000*ones(m, 1);
            model.ub = 1000*ones(m, 1);
            model.rev = ones(m, 1);
            model.c = zeros(m, 1);
            model.b = zeros(n, 1);
            model.genes = {'g1'};
            model.grRules = repmat({'g1'}, m, 1);
            model.rxnGeneMat = sparse(ones(m, 1));
        end

        function model = modelWithOpenGlucose()
            model = tMetaNetX.smallModel();
            glucose = strcmp(model.metNames, 'D-glucose');
            model.metMiriams(glucose) = {[]};
            model.metFormulas(glucose) = {'C5H10O5'};
        end

        function model = keggModel()
            ids = {'C00002'; 'C00008'; 'C00031'; 'C00092'; 'C00022'; 'C00186'; 'C00003'; 'C00004'; 'C00009'; 'C00001'; 'C09999'};
            model.id = 'KEGG';
            model.name = 'KEGG';
            model.mets = ids;
            model.metNames = {'ATP'; 'ADP'; 'D-Glucose'; 'D-Glucose 6-phosphate'; 'Pyruvate'; '(S)-Lactate'; 'NAD+'; 'NADH'; 'Orthophosphate'; 'H2O'; 'unknown'};
            model.metFormulas = repmat({''}, numel(ids), 1);
            model.metComps = ones(numel(ids), 1);
            model.comps = {'s'};
            model.compNames = {''};
            model.rxns = {'R00299'; 'R90001'; 'R90002'; 'R90003'};
            model.rxnNames = model.rxns;
            model.S = sparse(numel(ids), 4);
            model.S([1 3 2 4], 1) = [-1 -1 1 1];         % hexokinase
            model.S([1 10 6 7 2 9 5 8], 2) = [-1 -1 -1 -1 1 1 1 1]; % not in the model
            model.S([1 11], 3) = [-1 1];                 % has a metabolite that is not in the model
            model.S([6 7 5 8], 4) = [-2 -2 2 2];         % LDH with other coefficients
            model.lb = -1000*ones(4, 1);
            model.ub = 1000*ones(4, 1);
            model.rev = ones(4, 1);
            model.c = zeros(4, 1);
            model.b = zeros(numel(ids), 1);
            model.genes = {'k1'; 'k2'};
            model.grRules = {'k1'; 'k2'; 'k2'; 'k2'};
            model.rxnGeneMat = sparse([1 0; 0 1; 0 1; 0 1]);
        end
    end

    methods
        function keggModel = keggInTwoCompartments(testCase, inner, outer)
            % Hexokinase in both compartments, and transport of glucose and pyruvate
            if nargin < 2
                [inner, outer] = deal('y', 'x');
            end
            keggModel = testCase.keggModel();
            keggModel.comps = {inner; outer};
            keggModel.compNames = {'Cytosol'; 'Extracellular'};
            n = numel(keggModel.mets);
            keggModel.mets = [keggModel.mets; strcat(keggModel.mets, '_x')];
            for field = {'metNames', 'metFormulas'}
                keggModel.(field{1}) = repmat(keggModel.(field{1}), 2, 1);
            end
            keggModel.metComps = repelem([1; 2], n, 1);
            keggModel.b = zeros(2*n, 1);
            S = keggModel.S;
            keggModel.S = sparse(2*n, 4);
            keggModel.S(1:n, 1) = S(:, 1);
            keggModel.S(n+1:2*n, 2) = S(:, 1);
            keggModel.S([3 n+3], 3) = [1 -1];
            keggModel.S([5 n+5], 4) = [1 -1];
            keggModel.rxns = {'R00299'; 'R00299_x'; 'R90010'; 'R90011'};
            keggModel.rxnNames = keggModel.rxns;
        end

        function report = quietMap(~, varargin) %#ok<STOUT,INUSD>
            evalc('[~, report] = mapKEGGToModel(varargin{:});');
        end

        function [model, report] = assign(testCase, model, varargin) %#ok<INUSD>
            evalc('[model, report] = assignMetaNetXIDs(model, ''mnxref'', testCase.ref, varargin{:});');
        end

        function report = reportWith(~, model, reference) %#ok<STOUT,INUSD>
            evalc('[~, report] = assignMetaNetXIDs(model, ''mnxref'', reference);');
        end

        function status = statusOfGlucose(testCase, model, rows, varargin)
            file = testCase.writeDecisions(rows);
            args = [{'keggModel', testCase.keggModel(), 'mnxref', testCase.ref, 'decisionFile', file}, varargin]; %#ok<NASGU>
            evalc('[~, report] = mapKEGGToModel(model, args{:});');
            status = report.mets.status(report.mets.keggId == "C00031");
        end

        function file = writeDecisions(testCase, rows)
            file = [tempname(testCase.folder) '.tsv'];
            header = {'type','name','content','entry','decision','note','mnxref','modelChange'};
            header = header(1:max([7 size(rows, 2)]));
            fid = fopen(file, 'w');
            fprintf(fid, '%s\n', strjoin(header, '\t'));
            for i = 1:size(rows, 1)
                fprintf(fid, '%s\n', strjoin(rows(i,:), '\t'));
            end
            fclose(fid);
        end
    end

    methods (Test)
        %% loadMNXref

        function referenceHasEntriesAndLookupTables(testCase)
            reference = testCase.ref;
            testCase.verifyEqual(reference.version, 'test');
            testCase.verifyEqual(numel(reference.rxn.id), 9);
            % The entry without a supported source is listed by number only
            testCase.verifyFalse(any(reference.chem.id == "MNXM500"));
            testCase.verifyEqual(reference.chem.otherIds, uint32(500));
            glucose = find(reference.chem.id == "MNXM104");
            key = find(reference.chemXref.key == "hmdb:HMDB0000122");
            testCase.verifyEqual(reference.chemXref.entry(reference.chemXref.first(key)), glucose);
            % An obsolete identifier links to the entry, but its text is no name
            testCase.verifyTrue(any(reference.chemXref.key == "bigg.metabolite:glc__D"));
            testCase.verifyTrue(any(reference.names.key == "dextrose"));
            testCase.verifyFalse(any(contains(reference.names.key, "fantasy")));
            % H+ and water are apart from the other participants
            testCase.verifyEqual(reference.rxn.nMet(reference.rxn.id == "MNXR104"), 3);
            testCase.verifyEqual(reference.rxn.nWater(reference.rxn.id == "MNXR104", 1), -1);
            testCase.verifyEqual(reference.rxn.nProton(reference.rxn.id == "MNXR104", 1), 1);
            % Overview maps are left out
            testCase.verifyEqual(reference.pathways, ["00010"; "00620"]);
        end

        function referenceIsReadFromStoredFile(testCase)
            stored = loadMNXref('version', 'test', 'dataDir', testCase.folder);
            testCase.verifyEqual(stored.chem.id, testCase.ref.chem.id);
        end

        %% assignMetaNetXIDs

        function checkLeavesModelUnchanged(testCase)
            model = testCase.smallModel();
            [checked, report] = testCase.assign(model);
            testCase.verifyEqual(checked, model);
            testCase.verifyEqual(report.mets.newId, report.mets.current);
        end

        function metaboliteStatuses(testCase)
            [~, report] = testCase.assign(testCase.smallModel());
            status = @(name) report.mets.status(find(report.mets.name == name, 1));
            detail = @(name) report.mets.detail(find(report.mets.name == name, 1));
            testCase.verifyEqual(status("ATP"), "confirmed");
            testCase.verifyEqual(status("ADP"), "new");
            % The successor over two steps
            testCase.verifyEqual(status("phosphate"), "update");
            testCase.verifyEqual(report.mets.proposed(5), "MNXM103");
            testCase.verifyEqual(detail("D-glucose"), "other form of the same compound");
            testCase.verifyEqual(detail("D-glucose 6-phosphate"), "id is not in MNXref");
            testCase.verifyEqual(detail("pyruvate"), "another compound");
            testCase.verifyEqual(detail("succinate"), "hydrogen and charge differ");
            testCase.verifyEqual(detail("malate"), "several entries fit");
            testCase.verifyEqual(detail("citrate"), "several entries fit");
            testCase.verifyEqual(detail("Gly"), "one kind of evidence only");
            testCase.verifyEqual(detail("unused compound"), "entry is in no reaction");
            testCase.verifyEqual(detail("unknown"), "no candidate");
            testCase.verifyTrue(all(report.mets.status(12:17) == "open"));
        end

        function reactionStatuses(testCase)
            [~, report] = testCase.assign(testCase.smallModel());
            testCase.verifyEqual(report.rxns.status, ["confirmed"; "update"; "new"; "not eligible"; "not eligible"; "replace"; "open"]);
            testCase.verifyEqual(report.rxns.proposed(1:3), ["MNXR101"; "MNXR102"; "MNXR103"]);
            testCase.verifyEqual(report.rxns.detail(4:5), ["exchange"; "pseudoreaction"]);
            testCase.verifyEqual(report.rxns.detail(7), "a metabolite has no candidate");
        end

        function writeAddsAndUpdatesOnly(testCase)
            [model, report] = testCase.assign(testCase.smallModel(), 'write', true);
            ids = extractMiriam(model.metMiriams, 'metanetx.chemical');
            testCase.verifyEqual(ids([3 4 5 6 8]), {'MNXM101'; 'MNXM102'; 'MNXM103'; 'MNXM105'; 'MNXM108'});
            testCase.verifyEqual(ids, cellstr(report.mets.newId));
            kegg = extractMiriam(model.metMiriams, 'kegg.compound');
            testCase.verifyEqual(kegg{4}, 'C00008');
        end

        function updateReplacesExceptOtherCompounds(testCase)
            model = testCase.assign(testCase.smallModel(), 'write', true, 'update', true);
            ids = extractMiriam(model.metMiriams, 'metanetx.chemical');
            testCase.verifyEqual(ids([6 7 18]), {'MNXM104'; 'MNXM106'; 'MNXM104'});
            % Another compound is written after a decision only
            testCase.verifyEqual(ids{8}, 'MNXM108');
            again = testCase.assign(model, 'write', true, 'update', true);
            testCase.verifyEqual(again, model);
        end

        function updateNeedsWrite(testCase)
            testCase.verifyError(@() assignMetaNetXIDs(testCase.smallModel(), 'mnxref', testCase.ref, 'update', true), ...
                'RAVEN:assignMetaNetXIDs:options');
        end

        function decisionsAreApplied(testCase)
            file = testCase.writeDecisions({ ...
                'met','pyruvate','C3H3O3','MNXM107','accept','','test'; ...
                'met','citrate','C6H5O7','MNXM116','reject','','test'; ...
                'met','ATP','C10H12N5O13P3','','none','','test'; ...
                'met','Gly','C2H5NO2','','defer','','test'; ...
                'rxn','ATPM','','MNXR104','accept','','test'; ...
                'met','ADP','C1','MNXM101','accept','','test'; ...
                'met','absent','C1','MNXM101','accept','','test'});
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('RAVEN:assignMetaNetXIDs:decisions'));
            [model, report] = testCase.assign(testCase.smallModel(), 'write', true, 'decisionFile', file);
            ids = extractMiriam(model.metMiriams, 'metanetx.chemical');
            testCase.verifyEqual(ids{8}, 'MNXM107');
            testCase.verifyEmpty(ids{3});
            testCase.verifyEqual(report.mets.status(3), "none");
            % One of the two equal entries is left for citrate
            testCase.verifyEqual(report.mets.proposed(14), "MNXM117");
            testCase.verifyEqual(ids{4}, 'MNXM102');
            testCase.verifyEqual(report.ignoredDecisions.problem, ["the formula or equation has changed"; ...
                "the formula or equation has changed"; "no metabolite with this name"]);
        end

        function reactionDecisionsAreApplied(testCase)
            file = testCase.writeDecisions({ ...
                'rxn','ATPM','ATP[c] + H2O[c] = ADP[c] + H+[c] + phosphate[c]','MNXR104','accept','','test'; ...
                'rxn','GLCt','D-glucose[e] = D-glucose[c]','MNXR103','reject','','test'; ...
                'rxn','HEX','ATP[c] + D-glucose[c] = ADP[c] + D-glucose 6-phosphate[c] + H+[c]','','none','','test'});
            [model, report] = testCase.assign(testCase.smallModel(), 'write', true, 'decisionFile', file);
            testCase.verifyEmpty(report.ignoredDecisions);
            testCase.verifyEqual(report.rxns.status, ["none"; "update"; "open"; "not eligible"; "not eligible"; "replace"; "open"]);
            ids = extractMiriam(model.rxnMiriams, 'metanetx.reaction');
            testCase.verifyEqual(string(ids), [""; "MNXR102"; ""; ""; ""; "MNXR104"; ""]);
        end

        function modelChangesAreListed(testCase)
            % The first is marked, the second not, the third does not apply
            file = testCase.writeDecisions({ ...
                'met','pyruvate','C3H3O3','MNXM107','accept','should be lactate','test','yes'; ...
                'met','Gly','C2H5NO2','MNXM118','accept','','test',''; ...
                'met','ADP','C1','MNXM101','accept','','test','yes'});
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('RAVEN:assignMetaNetXIDs:decisions'));
            [~, report] = testCase.assign(testCase.smallModel(), 'decisionFile', file, 'reportFile', fullfile(testCase.folder, 'changes'));
            testCase.verifyEqual(report.modelChanges.name, "pyruvate");
            testCase.verifyEqual(report.modelChanges.note, "should be lactate");
            testCase.verifyTrue(isfile(fullfile(testCase.folder, 'changes_modelChanges.tsv')));
            [~, report] = testCase.assign(testCase.smallModel());
            testCase.verifyEmpty(report.modelChanges);
        end

        function decisionFileIsChecked(testCase)
            file = testCase.writeDecisions({'met','ATP','','MNXM101','yes','',''});
            testCase.verifyError(@() testCase.assign(testCase.smallModel(), 'decisionFile', file), ...
                'RAVEN:readMNXdecisions:format');
        end

        function reviewPageHasOpenCards(testCase)
            file = fullfile(testCase.folder, 'review.html');
            [~, report] = testCase.assign(testCase.smallModel(), 'reviewFile', file);
            page = fileread(file);
            text = regexp(page, '<script type="application/json" id="data">(.*?)</script>', 'tokens', 'once');
            data = jsondecode(text{1});
            if ~iscell(data.cards)
                data.cards = num2cell(data.cards);
            end
            names = cellfun(@(c) string(c.name), data.cards);
            expected = unique(report.mets.name(report.mets.needsDecision));
            testCase.verifyEqual(sort(names(:)), sort(expected));
            testCase.verifyTrue(all(ismember(["pyruvate"; "malate"; "citrate"], names)));
            testCase.verifyFalse(ismember("unknown", names));
            % MNXref has two equal entries for citrate; malate has a form without stereochemistry
            isEqual = cellfun(@(c) c.isEqual, data.cards);
            testCase.verifyEqual(names(isEqual), "citrate");
        end

        function reportFilesAreWritten(testCase)
            file = fullfile(testCase.folder, 'report.tsv');
            testCase.assign(testCase.smallModel(), 'reportFile', file);
            mets = readtable(fullfile(testCase.folder, 'report_mets.tsv'), 'FileType', 'text', 'Delimiter', '\t');
            testCase.verifyEqual(height(mets), 18);
            testCase.verifyTrue(isfile(fullfile(testCase.folder, 'report_rxns.tsv')));
        end

        function databaseIdsAreOneKindOfEvidence(testCase)
            % Ids of two databases, without support of the name or a reaction
            model = testCase.smallModel();
            model.metFormulas{17} = 'C4H2O4';
            model.metCharges(17) = -2;
            model.metMiriams{17} = struct('name', {{'kegg.compound'; 'chebi'}}, 'value', {{'C00122'; 'CHEBI:29806'}});
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.mets.status(17), "open");
            testCase.verifyEqual(report.mets.detail(17), "one kind of evidence only");
            testCase.verifyEqual(report.mets.candidates(17), "MNXM113");
        end

        function structuresAreEvidence(testCase)
            % Without a KEGG id the name and the InChI are two kinds of evidence
            model = testCase.smallModel();
            model.metMiriams{9} = [];
            model.inchis = repmat({''}, numel(model.mets), 1);
            model.inchis{9} = 'InChI=1S/C3H6O3/c1-2(4)3(5)6/h2,4H,1H3,(H,5,6)/p-1/t2-/m0/s1';
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.mets.proposed(9), "MNXM108");
            testCase.verifyEqual(report.mets.evidence(9), "several kinds of evidence");
        end

        function threeDirectionsAreAnOption(testCase)
            % Without a formula (S)-lactate has its name, KEGG id and reaction
            model = testCase.smallModel();
            model.metFormulas{9} = '';
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.mets.status(9), "new");
            [~, report] = testCase.assign(model, 'directions', false);
            testCase.verifyEqual(report.mets.status(9), "open");
            testCase.verifyEqual(report.mets.candidates(9), "MNXM108");
        end

        function antiportIsEvidence(testCase)
            % ATP is in both compartments of the reaction
            model = testCase.smallModel();
            model.metNames(16:17) = {'ATP'; '(S)-lactate'};
            model.metComps(16:17) = 2;
            model.metMiriams(16:17) = {[]};
            model.metFormulas{16} = model.metFormulas{3};
            model.metFormulas([9 17]) = {''};
            model.S(:, strcmp(model.rxns, 'LDH')) = 0;
            model.S(:, strcmp(model.rxns, 'REST')) = 0;
            model.S([3 17 16 9], strcmp(model.rxns, 'REST')) = [-1 -1 1 1];
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.mets.proposed(9), "MNXM108");
            testCase.verifyEqual(report.rxns.proposed(end), "MNXR109");
        end

        function nameOfAnotherEntryNeedsDecision(testCase)
            % KEGG id and structure are of (S)-malate, the name is of the entry malate
            model = testCase.smallModel();
            model.inchis = repmat({''}, numel(model.mets), 1);
            model.inchis{13} = 'InChI=1S/C4H6O5/c5-2(4(8)9)1-3(6)7/h2,5H,1H2,(H,6,7)(H,8,9)/p-2/t2-/m0/s1';
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.mets.status(13), "open");
            testCase.verifyEqual(report.mets.detail(13), "name belongs to another entry");
        end

        function decisionsAboutProtonsAreListed(testCase)
            file = testCase.writeDecisions({'met','H+','H','','none','','test'});
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('RAVEN:assignMetaNetXIDs:decisions'));
            [~, report] = testCase.assign(testCase.smallModel(), 'decisionFile', file);
            testCase.verifyEqual(report.mets.status(1), "confirmed");
            testCase.verifyEqual(report.ignoredDecisions.problem, "H+ and water have a fixed entry");
        end

        function decisionReplacesMoreSpecificId(testCase)
            % The present id has the stereochemistry that the decided entry lacks
            file = testCase.writeDecisions({'met','malate','C4H4O5','MNXM115','accept','','test'});
            model = testCase.smallModel();
            malate = strcmp(model.metNames, 'malate');
            model = editMiriam(model, 'met', malate, 'metanetx.chemical', 'MNXM114', 'replace');
            reference = testCase.ref;
            reference.chem.inchikey(reference.chem.id == "MNXM115") = "BJEPYKJPYRNKOW-UHFFFAOYSA-L";
            evalc(['[~, report] = assignMetaNetXIDs(model, ''mnxref'', reference, ''write'', true, ' ...
                '''decisionFile'', file);']);
            testCase.verifyEqual(report.mets.newId(malate), "MNXM115");
        end

        function severalIdsNeedUpdate(testCase)
            % MNXM901 has the successor MNXM103, and MNXM104 is another compound
            model = testCase.smallModel();
            phosphate = strcmp(model.metNames, 'phosphate');
            model.metMiriams{phosphate} = struct('name', {{'kegg.compound'; 'metanetx.chemical'; 'metanetx.chemical'}}, ...
                'value', {{'C00009'; 'MNXM901'; 'MNXM104'}});
            [~, report] = testCase.assign(model, 'write', true);
            testCase.verifyEqual(report.mets.status(phosphate), "replace");
            testCase.verifyEqual(report.mets.newId(phosphate), report.mets.current(phosphate));
            [~, report] = testCase.assign(model, 'write', true, 'update', true);
            testCase.verifyEqual(report.mets.newId(phosphate), "MNXM103");
        end

        function metaboliteIdsAreIdentifiers(testCase)
            % Without annotations, only the KEGG id leads from Gly to glycine
            model = testCase.smallModel();
            model.metMiriams(:) = {[]};
            [~, withoutIds] = testCase.assign(model);
            kegg = {'C00080';'C00001';'C00002';'C00008';'C00009';'C00031';'C00092';'C00022';'C00186';'C00003'; ...
                'C00004';'C00042';'C00149';'C00158';'C00037';'C00469';'x1';'C00031'};
            model.mets = strcat(kegg, '_', model.comps(model.metComps));
            [~, withIds] = testCase.assign(model);
            testCase.verifyEqual(withoutIds.mets.candidates(15), "");
            testCase.verifyEqual(withIds.mets.candidates(15), "MNXM118");
        end

        function modelsWithKEGGIdsAreMatched(testCase)
            model = testCase.smallModel();
            kegg = {'C00080';'C00001';'C00002';'C00008';'C00009';'C00031';'C00092';'C00022';'C00186';'C00003'; ...
                'C00004';'C00042';'C00149';'C00158';'C00037';'C00469';'x1';'C00031_e'};
            model.mets = kegg;
            evalc('[mapped, report] = mapKEGGToModel(model, ''keggModel'', testCase.keggModel(), ''mnxref'', testCase.ref);');
            testCase.verifyEqual(report.rxns.status, ["duplicate"; "mapped"; "partly mapped"; "duplicate"]);
            testCase.verifyEqual(mapped.mets(1:numel(kegg)), kegg);
        end

        function chargesThatAreAllZeroAreIgnored(testCase)
            model = testCase.smallModel();
            [~, report] = testCase.assign(rmfield(model, 'metCharges'));
            model.metCharges(:) = 0;
            [~, zeros] = testCase.assign(model);
            testCase.verifyEqual(zeros.mets, report.mets);
            testCase.verifyEqual(zeros.mets.proposed(3), "MNXM101");
        end

        function mainNameOfAnotherStructureNeedsDecision(testCase)
            % The id and the structure are those of (S)-lactate; two entries have the name
            model = testCase.smallModel();
            lactate = strcmp(model.metNames, '(S)-lactate');
            model.metNames{lactate} = 'lactic acid';
            model.metMiriams{lactate} = struct('name', {{'kegg.compound'; 'inchikey'}}, ...
                'value', {{'C00186'; 'JVTAAEKCZFNVCJ-REOHCLBHSA-M'}});
            report = testCase.reportWith(model, testCase.ref);
            testCase.verifyEqual(report.mets.proposed(lactate), "MNXM108");
            % It is the main name of the other entry, which has another structure
            reference = testCase.ref;
            other = reference.chem.id == "MNXM109";
            reference.chem.name(other) = "lactic acid";
            reference.chem.inchikey(other) = "AAAAAAAAAAAAAA-UHFFFAOYSA-N";
            report = testCase.reportWith(model, reference);
            testCase.verifyEqual(report.mets.detail(lactate), "name belongs to another entry");
        end

        function orderOfMetabolitesDoesNotMatter(testCase)
            model = testCase.smallModel();
            [~, report] = testCase.assign(model);
            order = numel(model.mets):-1:1;
            [~, reversed] = testCase.assign(permuteModel(model, order, 'mets'));
            columns = {'status', 'proposed'};
            testCase.verifyEqual(reversed.mets(:, columns), report.mets(order, columns));
            testCase.verifyEqual(reversed.rxns(:, columns), report.rxns(:, columns));
        end

        function decisionsDistinguishEqualNames(testCase)
            % Two compounds with one name in a compartment: the id is part of the name
            model = testCase.smallModel();
            model.metNames{17} = 'pyruvate';
            model.metFormulas{17} = 'C3H3O3';
            file = testCase.writeDecisions({'met','pyruvate (s_0008)','C3H3O3','MNXM107','accept','','test'});
            [~, report] = testCase.assign(model, 'decisionFile', file);
            testCase.verifyEqual(report.mets.evidence(8), "decision");
            testCase.verifyNotEqual(report.mets.evidence(17), "decision");
            testCase.verifyEmpty(report.ignoredDecisions);
        end

        function emptyStringsAreNoFiles(testCase)
            before = dir(pwd);
            testCase.assign(testCase.smallModel(), 'decisionFile', "", 'reviewFile', "", 'reportFile', "");
            testCase.verifyEqual(numel(dir(pwd)), numel(before));
        end

        function protonsAndWaterAreFoundWithoutPlainFormula(testCase)
            [~, expected] = testCase.assign(testCase.smallModel());
            model = testCase.smallModel();
            model.metFormulas(1:2) = {'H1'; 'H2O1'};
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.rxns.status, expected.rxns.status);
            model.metFormulas(1:2) = {''; ''};
            [~, report] = testCase.assign(model);
            testCase.verifyEqual(report.rxns.status, expected.rxns.status);
        end

        %% mapIDsViaMNXref

        function identifiersAreTranslated(testCase)
            map = @(type, ids, source, target) mapIDsViaMNXref(type, ids, source, target, 'mnxref', testCase.ref);
            testCase.verifyEqual(map('mets', {'C00031'; 'C99999'}, 'kegg.compound', 'chebi'), {{'4167'}; cell(0,1)});
            testCase.verifyEqual(map('mets', 'CHEBI:4167', 'chebi', 'metanetx.chemical'), {{'MNXM104'}});
            testCase.verifyEqual(map('mets', 'MNXM903', 'metanetx.chemical', 'kegg.compound'), {{'C00002'; 'C00008'}});
            testCase.verifyEqual(map('rxns', 'MNXR901', 'metanetx.reaction', 'kegg.reaction'), {{'R00703'}});
            % The reference has no identifiers of this database
            testCase.verifyEqual(map('mets', 'C00031', 'kegg.compound', 'kegg.drug'), {cell(0,1)});
            testCase.verifyError(@() map('rxns', 'R00299', 'kegg.reaction', 'chebi'), 'RAVEN:mapIDsViaMNXref:database');
        end

        function referenceIsBuiltOnlyFromCompleteTables(testCase)
            source = fullfile(testCase.folder, 'empty');
            copyfile(fullfile(testCase.ravenRoot, 'tests', 'function_tests', 'test_data', 'mnxref'), source);
            fclose(fopen(fullfile(source, 'chem_depr.tsv'), 'w'));
            target = fullfile(testCase.folder, 'target');
            testCase.verifyError(@() loadMNXref('version', 'test', 'sourceDir', source, 'dataDir', target), ...
                'RAVEN:loadMNXref:emptyFile');
            testCase.verifyEmpty(dir(fullfile(target, '*.mat')));
        end

        %% mapKEGGToModel

        function keggReactionsGetModelMetabolites(testCase)
            model = testCase.smallModel();
            evalc('[mapped, report] = mapKEGGToModel(model, ''keggModel'', testCase.keggModel(), ''mnxref'', testCase.ref);');
            testCase.verifyEqual(report.rxns.status, ["duplicate"; "mapped"; "partly mapped"; "duplicate"]);
            testCase.verifyEqual(report.rxns.matches([1 4]), ["HEX"; "LDH"]);
            testCase.verifyEqual(mapped.rxns(end-1:end), {'R90001'; 'R90002'});
            % Only the unknown compound is added
            testCase.verifyEqual(mapped.mets(end), {'C09999'});
            testCase.verifyEqual(numel(mapped.mets), numel(model.mets)+1);
            testCase.verifyEqual(mapped.metNames{end}, 'unknown (C09999)');
            testCase.verifyEqual(mapped.comps, model.comps);
            % Hydrolysis of ATP and oxidation of lactate release one H+ each
            i = strcmp(mapped.rxns, 'R90001');
            testCase.verifyEqual(full(mapped.S(1:5, i)), [2; -1; -1; 1; 1]);
            % The gene of the removed duplicate is not used elsewhere
            testCase.verifyEqual(mapped.genes, {'g1'; 'k2'});
            testCase.verifyEqual(report.rxns.grRule(1), "k1");
            testCase.verifyEqual(mapped.rxnMiriams{1}.value{strcmp(mapped.rxnMiriams{1}.name, 'kegg.reaction')}, 'R00299');
        end

        function genesMissingInTheModelAreReported(testCase)
            % HEX gets the gene of R00299, LDH has g1 only
            model = testCase.smallModel();
            model.genes = {'g1'; 'k1'};
            hex = strcmp(model.rxns, 'HEX');
            model.grRules{hex} = 'g1 or k1';
            model.rxnGeneMat = sparse([ones(numel(model.rxns), 1) hex]);
            report = testCase.quietMap(model, 'keggModel', testCase.keggModel(), 'mnxref', testCase.ref);
            testCase.verifyEqual(report.rxns.missingGenes, [""; ""; ""; "k2"]);
        end

        function keggDuplicatesCanStay(testCase)
            evalc(['mapped = mapKEGGToModel(testCase.smallModel(), ''keggModel'', testCase.keggModel(), ' ...
                '''mnxref'', testCase.ref, ''removeDuplicates'', ''none'', ''balanceProtons'', false);']);
            testCase.verifyEqual(numel(mapped.rxns), 11);
            testCase.verifyEqual(full(mapped.S(1, strcmp(mapped.rxns, 'R90001'))), 0);
        end

        function keggMetabolitesAreAddedToCompartment(testCase)
            evalc(['[mapped, report] = mapKEGGToModel(testCase.smallModel(), ''keggModel'', testCase.keggModel(), ' ...
                '''mnxref'', testCase.ref, ''comp'', ''e'', ''removeDuplicates'', ''comp'');']);
            testCase.verifyEqual(report.rxns.detail(1), "same equation in another compartment");
            testCase.verifyEqual(report.rxns.status(1), "mapped");
            testCase.verifyFalse(report.rxns.isRemoved(1));
            atp = find(report.mets.keggId == "C00002");
            testCase.verifyTrue(report.mets.isAdded(atp));
            i = strcmp(mapped.mets, char(report.mets.modelMet(atp)));
            testCase.verifyEqual(mapped.metComps(i), 2);
            testCase.verifyMatches(char(report.mets.modelMet(atp)), '^s_00(19|2\d)$');
            % Glucose is in this compartment already
            testCase.verifyEqual(report.mets.modelMet(report.mets.keggId == "C00031"), "s_0018");
        end

        function keggCompartmentsAreKept(testCase)
            % The names of the compartments agree, their ids do not
            keggModel = testCase.keggInTwoCompartments();
            evalc('[mapped, report] = mapKEGGToModel(testCase.smallModel(), ''keggModel'', keggModel, ''mnxref'', testCase.ref);');
            row = @(id) find(report.rxns.id == id);
            testCase.verifyTrue(all(report.rxns.hasCompartment));
            testCase.verifyEqual(report.rxns.status(row("R00299")), "duplicate");
            % The model has this reaction in the cytosol only
            testCase.verifyEqual(report.rxns.status(row("R00299_x")), "mapped");
            testCase.verifyEqual(report.rxns.detail(row("R00299_x")), "same equation in another compartment");
            testCase.verifyEqual(report.rxns.matches(row("R00299_x")), "HEX");
            testCase.verifyFalse(report.rxns.isRemoved(row("R00299_x")));
            used = mapped.S(:, strcmp(mapped.rxns, 'R00299_x')) ~= 0;
            testCase.verifyEqual(unique(mapped.metComps(used)), 2);
            % Transport of glucose is in the model, that of pyruvate is not
            testCase.verifyEqual(report.rxns.matches(row("R90010")), "GLCt");
            testCase.verifyEqual(report.rxns.status(row("R90011")), "mapped");
            testCase.verifyEqual(report.rxns.matches(row("R90011")), "");
            testCase.verifyEqual(report.rxns.balance(row("R90011")), "balanced");
        end

        function keggDuplicatesInAnyCompartmentCanBeRemoved(testCase)
            keggModel = testCase.keggInTwoCompartments();
            evalc(['[~, report] = mapKEGGToModel(testCase.smallModel(), ''keggModel'', keggModel, ' ...
                '''mnxref'', testCase.ref, ''removeDuplicates'', ''model'');']);
            testCase.verifyTrue(all(report.rxns.isRemoved(startsWith(report.rxns.id, "R00299"))));
        end

        function keggCompartmentsCanBeNamed(testCase)
            keggModel = testCase.keggInTwoCompartments();
            keggModel.compNames = {'Cyto'; 'Outside'};
            model = testCase.smallModel();
            testCase.verifyError(@() mapKEGGToModel(model, 'keggModel', keggModel, 'mnxref', testCase.ref), ...
                'RAVEN:mapKEGGToModel:compartment');
            comp = {'Cyto', 'c'; 'x', 'e'};
            evalc('[~, report] = mapKEGGToModel(model, ''keggModel'', keggModel, ''mnxref'', testCase.ref, ''comp'', comp);');
            testCase.verifyTrue(all(report.rxns.hasCompartment));
            testCase.verifyEqual(unique(report.mets.compartment), ["c"; "e"]);
            % One compartment for all is accepted too, and is no information
            evalc('[~, report] = mapKEGGToModel(model, ''keggModel'', keggModel, ''mnxref'', testCase.ref, ''comp'', ''c'');');
            testCase.verifyFalse(any(report.rxns.hasCompartment));
        end

        function keggModelsWithMixedInformation(testCase)
            % One compartment is that of the model, the other is the placeholder of KEGG models
            keggModel = testCase.keggInTwoCompartments();
            keggModel.comps{1} = 's';
            keggModel.compNames{1} = '';
            evalc('[~, report] = mapKEGGToModel(testCase.smallModel(), ''keggModel'', keggModel, ''mnxref'', testCase.ref);');
            testCase.verifyFalse(report.rxns.hasCompartment(report.rxns.id == "R00299"));
            testCase.verifyTrue(report.rxns.hasCompartment(report.rxns.id == "R00299_x"));
            testCase.verifyFalse(report.rxns.isRemoved(report.rxns.id == "R00299_x"));
        end

        function keggReactionsInTheModelKeepTheirCompartment(testCase)
            % The KEGG reactions were merged into the model before
            model = mergeModels({testCase.smallModel(), testCase.keggInTwoCompartments('c', 'e')}, ...
                'metParam', 'mets', 'supressWarnings', true);
            evalc('[mapped, report] = mapKEGGToModel(model, ''mnxref'', testCase.ref);');
            testCase.verifyTrue(all(report.rxns.hasCompartment));
            testCase.verifyFalse(report.rxns.isRemoved(report.rxns.id == "R00299_x"));
            testCase.verifyTrue(report.rxns.isRemoved(report.rxns.id == "R00299"));
            testCase.verifyEqual(mapped.comps, {'c'; 'e'});
        end

        function keggModelCanBeAddedTwice(testCase)
            % C09999 is not in the model and gets one metabolite per compartment
            keggModel = testCase.keggModel();
            evalc('first = mapKEGGToModel(testCase.smallModel(), ''keggModel'', keggModel, ''mnxref'', testCase.ref, ''comp'', ''c'');');
            evalc('second = mapKEGGToModel(first, ''keggModel'', keggModel, ''mnxref'', testCase.ref, ''comp'', ''e'', ''removeDuplicates'', ''comp'');');
            testCase.verifyEqual(sort(second.metComps(startsWith(second.mets, 'C09999'))), [1; 2]);
        end

        function repeatedKEGGModelAddsNothing(testCase)
            keggModel = testCase.keggModel();
            evalc('first = mapKEGGToModel(testCase.smallModel(), ''keggModel'', keggModel, ''mnxref'', testCase.ref);');
            evalc('[second, report] = mapKEGGToModel(first, ''keggModel'', keggModel, ''mnxref'', testCase.ref);');
            testCase.verifyEqual(second.rxns, first.rxns);
            testCase.verifyEqual(second.mets, first.mets);
            testCase.verifyEqual(sum(report.rxns.status == "duplicate"), 4);
        end

        function ownReactionWithKEGGIdIsKept(testCase)
            % R00200 has the equation of HEX and only metabolites of the model
            model = testCase.smallModel();
            model.rxns{strcmp(model.rxns, 'ATPM')} = 'R00200';
            model.S(:, strcmp(model.rxns, 'R00200')) = model.S(:, strcmp(model.rxns, 'HEX'));
            evalc('mapped = mapKEGGToModel(model, ''keggModel'', testCase.keggModel(), ''mnxref'', testCase.ref);');
            testCase.verifyTrue(all(ismember(model.rxns, mapped.rxns)));
        end

        function unusedCompartmentIsReported(testCase)
            keggModel = testCase.keggInTwoCompartments();
            testCase.verifyWarning(@() testCase.quietMap(testCase.smallModel(), 'keggModel', keggModel, ...
                'mnxref', testCase.ref, 'comp', 'c'), 'RAVEN:mapKEGGToModel:compartment');
        end

        function openKEGGMetabolitesAreOnTheReviewPage(testCase)
            % Glucose without KEGG id and another formula is open
            model = testCase.modelWithOpenGlucose();
            file = fullfile(testCase.folder, 'kegg.html');
            evalc('[~, report] = mapKEGGToModel(model, ''keggModel'', testCase.keggModel(), ''mnxref'', testCase.ref, ''reviewFile'', file);');
            testCase.verifyEqual(report.mets.status(report.mets.keggId == "C00031"), "open");
            text = regexp(fileread(file), '<script type="application/json" id="data">(.*?)</script>', 'tokens', 'once');
            data = jsondecode(text{1});
            % C09999 has the name of a metabolite of the model, but nothing else
            testCase.verifyEqual({data.cards.name}, {'C00031', 'C09999'});
            testCase.verifyEqual({data.cards.type}, {'kegg', 'kegg'});
            testCase.verifyEqual(data.cards(1).entries.id, 'D-glucose');
        end

        function keggDecisionsAreApplied(testCase)
            file = testCase.writeDecisions({ ...
                'kegg','C00031','D-Glucose','D-glucose','accept','','test'; ...
                'kegg','C00022','Pyruvate','','none','','test'; ...
                'kegg','C00008','ADP','ADP','reject','','test'; ...
                'kegg','C09999','unknown','absent','accept','','test'; ...
                'met','ATP','C10H12N5O13P3','MNXM101','accept','','test'});
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('RAVEN:mapKEGGToModel:decisions'));
            model = testCase.modelWithOpenGlucose();
            evalc('[~, report] = mapKEGGToModel(model, ''keggModel'', testCase.keggModel(), ''mnxref'', testCase.ref, ''decisionFile'', file);');
            status = @(id) report.mets.status(report.mets.keggId == id);
            testCase.verifyEqual(status("C00031"), "mapped");
            testCase.verifyEqual(status("C00022"), "not in model");
            testCase.verifyEqual(status("C00008"), "not in model");
            testCase.verifyEqual(report.ignoredDecisions.problem, "the model has no metabolite with this name");
            % The same file is read by assignMetaNetXIDs, which uses its own decisions
            [~, report] = testCase.assign(model, 'decisionFile', file);
            testCase.verifyEmpty(report.ignoredDecisions);
            testCase.verifyEqual(report.mets.evidence(3), "decision");
        end

        function lastKEGGDecisionIsUsed(testCase)
            model = testCase.modelWithOpenGlucose();
            accept = {'kegg','C00031','D-Glucose','D-glucose','accept','','test'};
            keep = {'kegg','C00031','Glucose','','none','','test'};
            later = {'kegg','C00031','D-Glucose','','defer','','test'};
            testCase.verifyEqual(testCase.statusOfGlucose(model, [accept; keep]), "not in model");
            testCase.verifyEqual(testCase.statusOfGlucose(model, [keep; accept]), "mapped");
            testCase.verifyEqual(testCase.statusOfGlucose(model, [accept; later]), "open");
            % The option pairs takes precedence over the file
            testCase.verifyEqual(testCase.statusOfGlucose(model, accept, 'pairs', {'C00031', ''}), "not in model");
        end

        function localisedKeggModelsAreMatched(testCase)
            % predictLocalization numbers the compartments, and names them with the ids
            keggModel = testCase.keggInTwoCompartments('1', '2');
            keggModel.compNames = {'c'; 'e'};
            evalc('[~, report] = mapKEGGToModel(testCase.smallModel(), ''keggModel'', keggModel, ''mnxref'', testCase.ref);');
            testCase.verifyTrue(all(report.rxns.hasCompartment));
            testCase.verifyEqual(unique(report.mets.compartment), ["c"; "e"]);
        end

        function keggPairsCanBeDecided(testCase)
            evalc(['[~, report] = mapKEGGToModel(testCase.smallModel(), ''keggModel'', testCase.keggModel(), ' ...
                '''mnxref'', testCase.ref, ''pairs'', {''C09999'', ''Gly''; ''C00002'', ''''});']);
            testCase.verifyEqual(report.mets.modelName(report.mets.keggId == "C09999"), "Gly");
            testCase.verifyEqual(report.mets.status(report.mets.keggId == "C00002"), "not in model");
            testCase.verifyError(@() mapKEGGToModel(testCase.smallModel(), 'keggModel', testCase.keggModel(), ...
                'mnxref', testCase.ref, 'pairs', {'C09999', 'absent'}), 'RAVEN:mapKEGGToModel:pairs');
        end

        function keggModelsNeedNoId(testCase)
            keggModel = rmfield(testCase.keggModel(), {'id', 'name'});
            model = rmfield(testCase.smallModel(), {'id', 'name'});
            evalc('[mapped, report] = mapKEGGToModel(model, ''keggModel'', keggModel, ''mnxref'', testCase.ref);');
            testCase.verifyEqual(report.rxns.status, ["duplicate"; "mapped"; "partly mapped"; "duplicate"]);
            testCase.verifyFalse(isfield(mapped, 'id'));
        end

        function keggModelIsRequired(testCase)
            testCase.verifyError(@() mapKEGGToModel(testCase.smallModel(), 'mnxref', testCase.ref), 'RAVEN:mapKEGGToModel:noKEGG');
        end
    end
end
