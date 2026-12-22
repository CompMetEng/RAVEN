classdef tGenomeData < RavenTestCase
% tGenomeData  Tests for the genome-data utilities used in homology-based
%              reconstruction (downloadGenomeData, getGeneData,
%              processProteinFastaFile, renameModelGenes).
%
%   Parsing and renaming are tested offline with small GFF3/FASTA fixtures
%   (one eukaryote, one prokaryote). The NCBI download is guarded and skips
%   when there is no internet connection.

    methods (Access = protected)
        function d = fixtureDir(testCase)
            d = fullfile(testCase.ravenRoot,'tests','function_tests', ...
                'test_data','genomeData');
        end
    end

    methods (Test)

        function getGeneDataReadsEukaryote(testCase)
            % gene -> mRNA -> CDS: the protein accession must come from the
            % CDS protein_id (NP_), not the mRNA transcript (NM_), and the
            % two CDS lines of one protein collapse to a single row.
            T = getGeneData(fullfile(testCase.fixtureDir(),'euk.gff'));
            testCase.verifyEqual(height(T), 2);
            i1 = find(strcmp(T.locus_tag,'LT1'),1);
            testCase.verifyEqual(T.old_locus_tag{i1}, 'OLD1');
            testCase.verifyEqual(T.GeneID{i1}, '111');
            testCase.verifyEqual(T.gene_name{i1}, 'AAA');
            testCase.verifyEqual(T.GenBank_protein{i1}, 'NP_111.1');
            i2 = find(strcmp(T.locus_tag,'LT2'),1);
            testCase.verifyEqual(T.GenBank_protein{i2}, 'NP_222.1');
        end

        function getGeneDataReadsProkaryote(testCase)
            % gene -> CDS directly.
            T = getGeneData(fullfile(testCase.fixtureDir(),'prok.gff'));
            testCase.verifyEqual(height(T), 1);
            testCase.verifyEqual(T.locus_tag{1}, 'b0001');
            testCase.verifyEqual(T.GeneID{1}, '333');
            testCase.verifyEqual(T.gene_name{1}, 'ccc');
            testCase.verifyEqual(T.GenBank_protein{1}, 'WP_333.1');
        end

        function getGeneDataWritesNoFileByDefault(testCase)
            prevFiles = dir('geneData.tsv');
            getGeneData(fullfile(testCase.fixtureDir(),'prok.gff'));
            testCase.verifyEqual(numel(dir('geneData.tsv')), numel(prevFiles));
        end

        function processProteinFastaFileRenamesHeaders(testCase)
            T   = getGeneData(fullfile(testCase.fixtureDir(),'euk.gff'));
            out = processProteinFastaFile(fullfile(testCase.fixtureDir(), ...
                'euk_protein.faa'), T, 'locus_tag', tempdir);
            testCase.addTeardown(@() delete(out));
            fa = readFasta(out);
            headers = {fa.Header};
            % NP_111.1 -> LT1, NP_222.1 -> LT2, NP_999.9 has no match and is kept
            testCase.verifyTrue(ismember('LT1', headers));
            testCase.verifyTrue(ismember('LT2', headers));
            testCase.verifyTrue(any(startsWith(headers, 'NP_999.9')));
        end

        function renameModelGenesRenamesGenesAndGrRules(testCase)
            model.id         = 'test';
            model.rxns       = {'r1'; 'r2'};
            model.genes      = {'LT1'; 'LT2'};
            model.grRules    = {'LT1'; 'LT1 or LT2'};
            model.rxnGeneMat = sparse([1 0; 1 1]);

            T = getGeneData(fullfile(testCase.fixtureDir(),'euk.gff'));
            evalc('m2 = renameModelGenes(model, T, ''locus_tag'', ''gene_name'');');

            testCase.verifyEqual(sort(m2.genes), {'AAA'; 'BBB'});
            testCase.verifyFalse(any(contains(m2.grRules, 'LT1')));
            testCase.verifyTrue(any(contains(m2.grRules, 'AAA')));
            testCase.verifyTrue(any(contains(m2.grRules, 'BBB')));
            testCase.verifyEqual(size(m2.rxnGeneMat,2), numel(m2.genes));
        end

        function renameModelGenesReadsTableFromFilePath(testCase)
            model.id         = 'test';
            model.rxns       = {'r1'; 'r2'};
            model.genes      = {'LT1'; 'LT2'};
            model.grRules    = {'LT1'; 'LT1 or LT2'};
            model.rxnGeneMat = sparse([1 0; 1 1]);

            T = table({'LT1'; 'LT2'}, {'AAA'; 'BBB'}, ...
                'VariableNames', {'locus_tag', 'gene_name'});
            tsvFile = [tempname '.tsv'];
            writetable(T, tsvFile, 'FileType', 'text', 'Delimiter', '\t');
            testCase.addTeardown(@() delete(tsvFile));
            output = evalc('m2 = renameModelGenes(model, tsvFile, ''locus_tag'', ''gene_name'');');

            testCase.verifySubstring(output, tsvFile);
            testCase.verifyEqual(sort(m2.genes), {'AAA'; 'BBB'});
            testCase.verifyEqual(m2.grRules, {'AAA'; 'AAA or BBB'});
        end

        function downloadGenomeDataDownloads(testCase)
            % Network test: download a small genome from NCBI Datasets.
            % Skipped when there is no internet connection.
            d = tempname; mkdir(d);
            testCase.addTeardown(@() rmdir(d,'s'));
            try
                [gff, faa] = downloadGenomeData('GCF_000005845.2', d, false);
            catch ME
                testCase.assumeFail(['Skipped, likely no internet connection: ' ME.message]);
                return
            end
            testCase.verifyTrue(isfile(gff));
            testCase.verifyTrue(isfile(faa));
        end


        function renameModelGenesDoesNotRenameTwice(testCase)
            % The new id of gene10 is the old id of gene2.
            model = struct('id', 't', 'rxns', {{'r1'; 'r2'; 'r3'}}, 'genes', {{'gene10'; 'gene2'}}, ...
                'grRules', {{'gene10'; 'gene2'; 'gene10 and gene2'}});
            model.rxnGeneMat = sparse([1 0; 0 1; 1 1]);
            T = table({'gene10'; 'gene2'}, {'gene2'; 'gene30'}, 'VariableNames', {'old', 'new'}); %#ok<NASGU>
            evalc('m = renameModelGenes(model, T, ''old'', ''new'');');
            testCase.verifyEqual(m.genes, {'gene2'; 'gene30'});
            testCase.verifyEqual(m.grRules, {'gene2'; 'gene30'; 'gene2 and gene30'});
            testCase.verifyEqual(full(m.rxnGeneMat), full(model.rxnGeneMat));
        end

        function renameModelGenesMergesGenesWithOneSymbol(testCase)
            model = struct('id', 't', 'rxns', {{'r1'; 'r2'}}, 'genes', {{'LT1'; 'LT2'; 'LT3'}}, ...
                'geneShortNames', {{'s1'; 's2'; 's3'}}, 'grRules', {{'LT1 or LT2'; '(LT1 and LT3) or (LT2 and LT3)'}});
            model.rxnGeneMat = sparse([1 1 0; 1 1 1]);
            T = table({'LT1'; 'LT2'}, {'psbA'; 'psbA'}, 'VariableNames', {'old', 'new'}); %#ok<NASGU>
            evalc('m = renameModelGenes(model, T, ''old'', ''new'');');
            testCase.verifyEqual(m.genes, {'psbA'; 'LT3'});
            testCase.verifyEqual(m.geneShortNames, {'s1'; 's3'});
            testCase.verifyEqual(m.grRules, {'psbA'; 'psbA and LT3'});
            testCase.verifyEqual(full(m.rxnGeneMat), [1 0; 1 1]);
        end

        function renameModelGenesReadsNumericIdentifiers(testCase)
            % The GeneID column of a file and of a table holds only numbers.
            model = struct('id', 't', 'rxns', {{'r1'}}, 'genes', {{'LT1'}}, 'grRules', {{'LT1'}});
            model.rxnGeneMat = sparse(1);
            T = table({'LT1'; 'LT2'}, [105723799; NaN], 'VariableNames', {'locus_tag', 'GeneID'});
            f = [tempname '.tsv'];
            writetable(T, f, 'FileType', 'text', 'Delimiter', '\t');
            testCase.addTeardown(@() delete(f));
            for source = {T, f}
                geneTable = source{1}; %#ok<NASGU>
                evalc('m = renameModelGenes(model, geneTable, ''locus_tag'', ''GeneID'');');
                testCase.verifyEqual(m.genes, {'105723799'});
                testCase.verifyEqual(m.grRules, {'105723799'});
            end
        end

        function processProteinFastaFileKeepsHeadersWithoutValue(testCase)
            % WP_2.1 has no locus_tag; WP_3.1 is the protein of two genes.
            f = [tempname '.faa']; fid = fopen(f, 'w');
            fprintf(fid, '>WP_1.1 enzyme\nMAAA\n>WP_2.1 other\nMCCC\n>WP_3.1 shared\nMDDD\n'); fclose(fid);
            T = table({'LT1'; ''; 'LT3'; 'LT4'}, {'WP_1.1'; 'WP_2.1'; 'WP_3.1'; 'WP_3.1'}, ...
                'VariableNames', {'locus_tag', 'GenBank_protein'}); %#ok<NASGU>
            evalc('out = processProteinFastaFile(f, T, ''locus_tag'', tempdir);');
            testCase.addTeardown(@() delete(f, out));
            fa = readFasta(out);
            testCase.verifyEqual({fa.Header}, {'LT1', 'WP_2.1 other', 'LT3', 'LT4'});
            testCase.verifyEqual({fa.Sequence}, {'MAAA', 'MCCC', 'MDDD', 'MDDD'});
        end
    end
end
