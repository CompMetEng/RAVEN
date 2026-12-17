function rows = readTsv(filename)
% readTsv  Read a tab-delimited file with a header line into a struct array.
%
% Every field is a char row vector, empty fields give ''. A missing file gives an
% empty struct array with no fields. Rows keep the order of the file.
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
text = strrep(text, sprintf('\r\n'), newline);
lines = strsplit(text, newline, 'CollapseDelimiters', false);
if ~isempty(lines) && isempty(lines{end})
    lines(end) = [];
end
if isempty(lines)
    return;
end
header = strsplit(lines{1}, sprintf('\t'), 'CollapseDelimiters', false);
for i = 2:numel(lines)
    cells = strsplit(lines{i}, sprintf('\t'), 'CollapseDelimiters', false);
    cells(end+1:numel(header)) = {''};
    for j = 1:numel(header)
        rows(i-1).(header{j}) = cells{j}; %#ok<AGROW>
    end
end
end
