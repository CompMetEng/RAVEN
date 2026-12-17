function rows = readTsv(filename)
% readTsv  Read a tab-delimited file with a header line into a struct array.
%
% Every field is a char row vector, empty fields give ''. A field can be quoted with double
% quotes, as the csv module of Python writes a field that holds a quote, a tab or a line
% break; a quote inside a quoted field is doubled. A missing file gives an empty struct array
% with no fields. Rows keep the order of the file.
%
% Parameters
% ----------
% filename : char
%     path to the file.
%
% Returns
% -------
% rows : struct array
%     one element per data line, one field per column of the header.

rows = struct([]);
if ~isfile(filename)
    return;
end
text = fileread(filename);
if contains(text, '"')
    table = splitRecords(text);
else
    % no quoted field: split at the line breaks and the tabs, which is much faster
    lines = strsplit(strrep(strrep(text, sprintf('\r\n'), newline), sprintf('\r'), newline), ...
        newline, 'CollapseDelimiters', false);
    lines = lines(~cellfun(@isempty, lines));
    table = cellfun(@(l) strsplit(l, sprintf('\t'), 'CollapseDelimiters', false), lines, ...
        'UniformOutput', false);
end
if isempty(table)
    return;
end
header = table{1};
for i = 2:numel(table)
    cells = table{i};
    cells(end+1:numel(header)) = {''};
    for j = 1:numel(header)
        rows(i-1).(header{j}) = cells{j}; %#ok<AGROW>
    end
end
end

function records = splitRecords(text)
% Split the text into records of fields; handles quoted fields and CRLF or LF line ends.
records = {};
fields = {};
field = '';
inQuotes = false;
i = 1;
n = numel(text);
pending = false;        % a record has started (a field, a tab or a quote has been read)
while i <= n
    c = text(i);
    if inQuotes
        if c == '"'
            if i < n && text(i+1) == '"'
                field(end+1) = '"'; %#ok<AGROW>
                i = i + 1;
            else
                inQuotes = false;
            end
        else
            field(end+1) = c; %#ok<AGROW>
        end
    elseif c == '"' && isempty(field)
        inQuotes = true;
        pending = true;
    elseif c == sprintf('\t')
        fields{end+1} = field; %#ok<AGROW>
        field = '';
        pending = true;
    elseif c == sprintf('\n') || c == sprintf('\r')
        if c == sprintf('\r') && i < n && text(i+1) == sprintf('\n')
            i = i + 1;
        end
        if pending || ~isempty(field)
            fields{end+1} = field; %#ok<AGROW>
            records{end+1} = fields; %#ok<AGROW>
        end
        fields = {};
        field = '';
        pending = false;
    else
        field(end+1) = c; %#ok<AGROW>
        pending = true;
    end
    i = i + 1;
end
if pending || ~isempty(field)
    fields{end+1} = field;
    records{end+1} = fields;
end
end
