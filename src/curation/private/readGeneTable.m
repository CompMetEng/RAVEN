function geneTable = readGeneTable(geneTable)
% readGeneTable  Gene-mapping table with every column as text.
%
% Parameters
% ----------
% geneTable : table | char
%     a MATLAB table, or the path to a tab-delimited file with a header row.
%
% Returns
% -------
% geneTable : table
%     the table, with every column as a cell array of char. A missing value
%     becomes ''.

    if ~istable(geneTable)
        opts = detectImportOptions(geneTable, 'FileType', 'text', 'Delimiter', '\t', ...
            'ReadVariableNames', true);
        % Numeric identifiers, such as GeneID, are read as text
        opts = setvartype(opts, opts.VariableNames, 'char');
        geneTable = readtable(geneTable, opts);
    end
    for name = geneTable.Properties.VariableNames
        geneTable.(name{1}) = toText(geneTable.(name{1}));
    end
end

function values = toText(values)
    if iscellstr(values)
        return
    elseif isnumeric(values)
        isMissing = isnan(values);
        values = compose('%.15g', double(values));
        values(isMissing) = {''};
    else
        values = string(values);
        values(ismissing(values)) = "";
        values = cellstr(values);
    end
end
