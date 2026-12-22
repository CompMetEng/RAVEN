function processedFaaFile = processProteinFastaFile(faaFile, geneTable, headerCol, varargin)
% processProteinFastaFile  Rename protein FASTA headers using a gene mapping table.
%
% Reads a protein FASTA file (such as one downloaded by downloadGenomeData)
% and replaces each sequence header with the value from the specified
% geneTable column. A sequence is matched to a row through the
% GenBank_protein accession, which is the first token of the original
% FASTA header. A sequence whose accession is not found in geneTable, or has
% no value in the column, keeps its original header. A sequence whose
% accession belongs to several values, such as identical proteins of
% different genes, is written once per value. The numbers of renamed and
% kept sequences are printed.
%
% Parameters
% ----------
% faaFile : char
%     Path to the protein FASTA file (.faa) to process.
% geneTable : char | table
%     Either a path to a tab-delimited .tsv file produced by getGeneData,
%     or a MATLAB table variable. It must contain the columns
%     'GenBank_protein' and the column named by headerCol.
% headerCol : char
%     Name of the geneTable column whose values will replace each FASTA
%     header (for example 'locus_tag', 'gene_name', 'GenBank_protein').
%
% Name-Value Arguments
% --------------------
% outputDir : char
%     Directory where the processed FASTA file is saved. It is created if
%     missing. The output file name is the original base name with
%     '_processed' appended before the extension (default: current working
%     directory).
%
% Returns
% -------
% processedFaaFile : char
%     Full path to the written processed FASTA file.
%
% Examples
% --------
%     % Rename headers using locus_tag
%     [~, faa]  = downloadGenomeData('GCF_000002595.2');
%     geneTable = getGeneData('GCF_000002595.2', 'chlamy.tsv');
%     outFile   = processProteinFastaFile(faa, geneTable, 'locus_tag');
%
%     % Load both inputs from saved files, use gene_name as header
%     outFile = processProteinFastaFile('GCF_000002595.2_protein.faa', 'chlamy.tsv', 'gene_name');
%
%     % Save the processed file to a specific directory
%     outFile = processProteinFastaFile(faa, 'chlamy.tsv', 'locus_tag', 'results/');
%
% Notes
% -----
% GenBank_protein must contain accessions equal to the first
% whitespace-delimited token of each FASTA header (after '>'), for example
% WP_012345678.1. getGeneData takes the accession from the protein_id
% attribute of the CDS features of the GFF3 annotation, or from a GenBank
% entry of the Dbxref attribute when protein_id is empty.
	
    if nargin < 1 || isempty(faaFile)
        error('processProteinFastaFile:missingInput', ...
            'faaFile is required. Provide a path to a protein FASTA (.faa) file.');
    end
    faaFile = char(faaFile);
    if ~isfile(faaFile)
        error('processProteinFastaFile:fileNotFound', ...
            'FASTA file not found: ''%s''.', faaFile);
    end

    if nargin < 2 || isempty(geneTable)
        error('processProteinFastaFile:missingInput', ...
            'geneTable is required. Provide a table variable or a path to a .tsv file.');
    end

    if nargin < 3 || isempty(headerCol)
        error('processProteinFastaFile:missingInput', ...
            'headerCol is required. Specify the geneTable column to use as the new FASTA header (e.g. ''locus_tag'').');
    end
    headerCol = char(headerCol);

    p = parseRAVENargs(varargin, {'outputDir', pwd});
    outputDir = char(p.outputDir);

    % Load gene table
    if ischar(geneTable) || isstring(geneTable)
        tsvPath = char(geneTable);
        if ~isfile(tsvPath)
            error('processProteinFastaFile:fileNotFound', ...
                'Gene table file not found: ''%s''.', tsvPath);
        end
        geneTable = readGeneTable(tsvPath);
    end

    if ~istable(geneTable)
        error('processProteinFastaFile:badInput', ...
            'geneTable must be a MATLAB table or a path to a .tsv file.');
    end
    geneTable = readGeneTable(geneTable);

    for col = {'GenBank_protein', headerCol}
        if ~ismember(col{1}, geneTable.Properties.VariableNames)
            error('processProteinFastaFile:missingColumn', ...
                'geneTable is missing required column: ''%s''.', col{1});
        end
    end

    % Rows of geneTable per protein accession, without the rows that lack a value
    isValid      = ~cellfun(@isempty, geneTable.GenBank_protein) & ~cellfun(@isempty, geneTable.(headerCol));
    headerValues = geneTable.(headerCol)(isValid);
    [proteinIDs, ~, group] = unique(geneTable.GenBank_protein(isValid));
    rowsOfProtein = accumarray(group(:), (1:numel(group))', [], @(x) {sort(x)});

    % Prepare output path
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    [~, baseName, ext] = fileparts(faaFile);
    processedFaaFile   = fullfile(outputDir, [baseName '_processed' ext]);


    % The protein accession is the first whitespace-delimited token of the
    % header (readFasta strips the leading '>')
    fastaStruct = readFasta(faaFile);
    accessions  = cellfun(@(x) strtok(x), {fastaStruct.Header}, 'UniformOutput', false);
    [isMatched, proteinIdx] = ismember(accessions, proteinIDs);

    % Genes with identical proteins can share one accession, so a sequence is
    % written once per distinct header value
    records = cell(1, numel(fastaStruct));
    for i = 1:numel(fastaStruct)
        record = fastaStruct(i);
        if isMatched(i)
            newHeaders = unique(headerValues(rowsOfProtein{proteinIdx(i)}), 'stable');
            record = repmat(record, 1, numel(newHeaders));
            [record.Header] = newHeaders{:};
        end
        records{i} = record;
    end
    writtenFasta = [records{:}];
    nMatched     = sum(isMatched);
    writeFasta(processedFaaFile, writtenFasta);

    fprintf('Processed FASTA written to: %s\n', processedFaaFile);
    fprintf('  Total sequences  : %d\n', numel(fastaStruct));
    fprintf('  Renamed          : %d\n', nMatched);
    fprintf('  Sequences written: %d\n', numel(writtenFasta));
    fprintf('  Kept (no match)  : %d\n', numel(fastaStruct) - nMatched);
end