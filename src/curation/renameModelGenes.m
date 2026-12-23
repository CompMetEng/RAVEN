function model = renameModelGenes(model, geneTable, fromCol, toCol)
% renameModelGenes  Replace gene identifiers in a RAVEN model.
%
% Replaces the identifiers in model.genes and model.grRules that are listed
% in column fromCol of a mapping table with the identifiers in column
% toCol. The table is produced by getGeneData or supplied manually. After
% renaming, model.rxnGeneMat is rebuilt.
%
% Parameters
% ----------
% model : struct
%     RAVEN model struct. It must contain model.genes and model.grRules.
% geneTable : table | char
%     Gene-mapping table, either
%       (a) a MATLAB table variable, or
%       (b) the path to a tab-delimited .tsv file, which is read with
%           every column as text.
% fromCol : char
%     Name of the column in geneTable whose values match the identifiers
%     in model.genes (for example 'locus_tag').
% toCol : char
%     Name of the column in geneTable with the new identifiers (for
%     example 'gene_name').
%
% Returns
% -------
% model : struct
%     Model struct with these fields changed:
%
%     - model.genes : gene list with the new identifiers.
%     - model.grRules : gene-reaction rules with the new identifiers.
%     - model.rxnGeneMat : sparse matrix rebuilt for the new gene list.
%
% Examples
% --------
%     model     = readYAMLmodel('iCre1355.yml');
%     geneTable = getGeneData('GCF_000002595.2', 'chlamy.tsv');
%     model     = renameModelGenes(model, geneTable, 'locus_tag', 'gene_name');
%
%     % Supply a TSV file path directly
%     model = renameModelGenes(model, 'chlamy.tsv', 'locus_tag', 'gene_name');
%
% Notes
% -----
% * Genes with no entry in fromCol, or whose toCol value is empty, are left
%   unchanged, and a warning lists them.
% * If a fromCol value occurs in several rows, the first row with a
%   non-empty toCol value is used. Values are trimmed of surrounding
%   whitespace.
% * Genes that get the same new identifier are merged into one gene, which
%   keeps the annotation of the first, and a warning lists them.
% * An identifier is replaced only where it is delimited by whitespace,
%   parentheses or the start or end of the rule, so 'gene1' is not
%   replaced inside 'gene10'.
% * Unnecessary outer parentheses are removed from the grRules and the
%   grRules are standardised with standardizeGrRules before and after
%   renaming. A warning is issued when standardizeGrRules reports rules
%   with potential issues.

    if nargin < 1 || isempty(model)
        error('renameModelGenes:missingInput', ...
            'model is required. Provide a RAVEN model struct.');
    end

    if nargin < 2 || isempty(geneTable)
        error('renameModelGenes:missingInput', ...
            'geneTable is required. Provide a table variable or a path to a .tsv file.');
    end

    if nargin < 3 || isempty(fromCol)
        error('renameModelGenes:missingInput', ...
            'fromCol is required. Specify the column in geneTable whose values match model.genes.');
    end

    if nargin < 4 || isempty(toCol)
        error('renameModelGenes:missingInput', ...
            'toCol is required. Specify the column in geneTable with the replacement identifiers.');
    end

    fromCol = char(fromCol);
    toCol   = char(toCol);

    % Load table if a file path was supplied
    if ischar(geneTable) || isstring(geneTable)
        tableFile = char(geneTable);
        if ~isfile(tableFile)
            error('renameModelGenes:fileNotFound', ...
                  'Table file not found: %s', tableFile);
        end
        geneTable = readGeneTable(tableFile);
        fprintf('Loaded gene table from file: %s  (%d rows)\n', ...
                tableFile, height(geneTable));
    end
    geneTable = readGeneTable(geneTable);

    % Validate column names
    if ~ismember(fromCol, geneTable.Properties.VariableNames)
        error('renameModelGenes:badColumn', ...
              'Column "%s" not found in geneTable.\nAvailable columns: %s', ...
              fromCol, strjoin(geneTable.Properties.VariableNames, ', '));
    end
    if ~ismember(toCol, geneTable.Properties.VariableNames)
        error('renameModelGenes:badColumn', ...
              'Column "%s" not found in geneTable.\nAvailable columns: %s', ...
              toCol, strjoin(geneTable.Properties.VariableNames, ', '));
    end

    % Build mapping: oldName → newName
    % Use only rows where both fromCol and toCol are non-empty. If a fromCol value maps to
    % multiple toCol values (isoforms), take the first non-empty one — gene names are
    % per-gene, not per-isoform.

    fromVals = geneTable.(fromCol);
    toVals   = geneTable.(toCol);

    % Build map (first occurrence wins for duplicates). Only genes with a
    % non-empty toCol value are mapped; the rest are left unchanged.
    nameMap = containers.Map('KeyType', 'char', 'ValueType', 'char');
    for i = 1:numel(fromVals)
        k = strtrim(fromVals{i});
        v = strtrim(toVals{i});
        if ~isempty(k) && ~isempty(v) && ~isKey(nameMap, k)
            nameMap(k) = v;
        end
    end

    % Standardize grRules before renaming to ensure consistent formatting for accurate replacement.
    fprintf('Removing unnecessary outer parentheses ...\n');
    model.grRules = removeUnnecessaryParentheses(model.grRules);
    
    fprintf('Standardizing grRules ...\n');
    [model.grRules, ~, indexes2check] = standardizeGrRules(model, true);
    if ~isempty(indexes2check)
        warning('renameModelGenes:potentialErrors', ...
            '%d grRules have potential issues. Review them before proceeding.', ...
            numel(indexes2check));
    end

    % Rename model.genes; genes without a mapping are left unchanged
    nGenes   = numel(model.genes);
    notFound = {};
    for i = 1:nGenes
        oldName = model.genes{i};
        if isKey(nameMap, oldName)
            model.genes{i} = nameMap(oldName);
        else
            notFound{end+1} = oldName; %#ok<AGROW>
        end
    end

    % Report genes that had no mapping and were left unchanged
    if ~isempty(notFound)
        warning('renameModelGenes:noMapping', ...
            '%d gene(s) in the model had no mapping in column "%s" and were left unchanged:\n  %s', ...
            numel(notFound), fromCol, strjoin(unique(notFound), ', '));
    end

    % Genes that get the same identifier become one gene
    [~, firstGene, geneGroup] = unique(model.genes, 'stable');
    isMerged = numel(firstGene) < nGenes;
    if isMerged
        mergedIds = model.genes(firstGene(accumarray(geneGroup(:), 1) > 1));
        warning('renameModelGenes:mergedGenes', ...
            'Several genes have the same new identifier and are merged: %s', strjoin(mergedIds, ', '));
        model = permuteModel(model, firstGene, 'genes');
    end

    % Rename genes inside grRules. Each word of a rule is looked up once, so a
    % new identifier that equals another old one is not renamed again
    [uniqueRules, ~, ruleIndex] = unique(model.grRules);
    canSimplify = ~ismember((1:numel(uniqueRules))', ruleIndex(indexes2check));
    for i = 1:numel(uniqueRules)
        [words, between] = regexp(uniqueRules{i}, '[^\s()]+', 'match', 'split');
        if isempty(words)
            continue
        end
        toRename = isKey(nameMap, words);
        if any(toRename)
            words(toRename) = values(nameMap, words(toRename));
        end
        parts = [between; [words, {''}]];
        uniqueRules{i} = [parts{:}];
        if isMerged && canSimplify(i)
            uniqueRules{i} = dropRepeatedGenes(uniqueRules{i});
        end
    end
    model.grRules = uniqueRules(ruleIndex);

    % Rebuild rxnGeneMat to match the updated gene list
    fprintf('Rebuilding rxnGeneMat ...\n');
    [model.grRules, model.rxnGeneMat, ~] = standardizeGrRules(model, true);
    
    fprintf('Done. %d genes renamed, %d left unchanged.\n', ...
            nGenes - numel(notFound), numel(notFound));
end

%--------------------------------------------------------------------------
%  Helper functions

function rule = dropRepeatedGenes(rule)
% Remove repeated genes in a complex and repeated complexes from a rule in
% disjunctive normal form.
    geneSets = cellfun(@(x) unique(x, 'stable'), grRuleToDNF(rule), 'UniformOutput', false);
    [~, keep] = unique(cellfun(@(x) strjoin(sort(x), ' '), geneSets, 'UniformOutput', false), 'stable');
    geneSets = cellfun(@(x) strjoin(x, ' and '), geneSets(keep), 'UniformOutput', false);
    if ~isempty(geneSets)
        rule = ['(' strjoin(geneSets, ') or (') ')'];
    end
end

function grRules = removeUnnecessaryParentheses(grRules)
% Remove unnecessary outer parentheses from grRules.
% e.g., '(A and (B or C))' → 'A and (B or C)'
%       '(A or B)' → 'A or B'
% but preserves '(A and B) or C' (outer parens are needed here)
%
% Checks if the opening parenthesis at position 1 closes before the end
% of the string. If yes, outer parens are necessary. If no, they can be
% removed recursively.

    nRxns = numel(grRules);
    for i = 1:nRxns
        rule = grRules{i};
        if isempty(rule)
            continue
        end
    
        % Recursively remove outer parentheses while they are unnecessary
        while length(rule) >= 2 && rule(1) == '(' && rule(end) == ')'
            % Count brackets to see when the opening paren closes
            parenCount = 0;
            closedEarly = false;
    
            for j = 1:length(rule)
                if rule(j) == '('
                    parenCount = parenCount + 1;
                elseif rule(j) == ')'
                    parenCount = parenCount - 1;
                    % If it reaches 0 before the end, outer parens are necessary
                    if parenCount == 0 && j < length(rule)
                        closedEarly = true;
                        break
                    end
                end
            end
    
            if closedEarly
                % Opening paren closes early → outer parens are needed
                break
            else
                % Opening paren only closes at the end → they're unnecessary
                rule = rule(2:end-1);
            end
        end
    
        grRules{i} = rule;
    end
end
