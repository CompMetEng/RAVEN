function out = parseYAML(filename)
% parseYAML  Read a YAML file into a tree of MATLAB structs and cells.
%
% Supports block-style mappings and sequences (indentation-based, including
% sequences of mappings written as `- key: value`),
% flow-style mappings and sequences (`{ key: value }`, `[a, b]`), quoted
% and unquoted scalars, and comments. Does not support multi-document
% files, anchors, aliases, tags, block scalars (`|`, `>`), or scalars that
% span several lines. A line that cannot be placed raises an error.
%
% The function parses YAML configuration and data files with nested
% mappings, sequences and scalars (for example condition files consumed by
% applyCondition). readYAMLmodel loads a cobra-format model YAML: it applies
% the model schema and returns a populated RAVEN model struct.
%
% Parameters
% ----------
% filename : char
%     path to the YAML file.
%
% Returns
% -------
% out : struct or cell or char or double or logical or []
%     MATLAB representation of the document:
%
%     - mapping  -> struct (keys sanitised to valid MATLAB field names)
%     - sequence -> cell column vector
%     - quoted or unquoted string -> char
%     - integer or float, .inf and .nan -> double
%     - true, false -> logical
%     - null / ~ / empty value -> []
%
% Examples
% --------
%     cfg = parseYAML('data/conditions/anaerobic.yml');
%
% See also
% --------
% readYAMLmodel

if ~isfile(filename)
    error('parseYAML:fileNotFound', 'File not found: %s', filename);
end

[lines, indents] = readYAMLLines(filename);
if isempty(lines)
    out = struct();
    return
end
[out, nextIdx] = parseNode(lines, 1, indents);
if nextIdx <= numel(lines)
    error('parseYAML:invalidLine', ...
        'The indentation or the format of this line is not supported: %s', lines{nextIdx});
end
end


function [lines, indents] = readYAMLLines(filename)
% Read filename into non-blank, comment-stripped content lines, paired
% with each line's leading-space indentation count. Document markers
% (`---`, `...`) are dropped.
fid = fopen(filename, 'r');
cleanup = onCleanup(@() fclose(fid));

lines = {};
indents = [];
tline = fgetl(fid);
while ischar(tline)
    content = stripComment(tline);
    trimmed = strtrim(content);
    if ~isempty(trimmed) && ~strcmp(trimmed, '---') && ~strcmp(trimmed, '...')
        indents(end+1,1) = numel(content) - numel(regexprep(content, '^ +', '')); %#ok<AGROW>
        lines{end+1,1} = trimmed; %#ok<AGROW>
    end
    tline = fgetl(fid);
end
end


function line = stripComment(line)
% Strip a trailing `# comment`. A `#` inside a quoted string or directly after another
% character is part of the text.
if ~any(line == '#')
    return
end
isComment = line == '#' & [true, isspace(line(1:end-1))] & ~insideQuotes(line);
line = line(1:find([isComment, true], 1) - 1);
end


function inside = insideQuotes(s)
% True for the characters of quoted scalars. A quote opens a scalar only where a scalar can
% start, so that an apostrophe in plain text (5'-AMP) is an ordinary character.
inside = false(1, numel(s));
if ~any(s == '''' | s == '"')
    return
end
quote = '';
i = 1;
while i <= numel(s)
    if isempty(quote)
        if (s(i) == '''' || s(i) == '"') && ...
                ~isempty(regexp(s(1:i-1), '(^[-\s]*|[:,\[{]\s*)$', 'once'))
            quote = s(i);
            inside(i) = true;
        end
    else
        inside(i) = true;
        isEscape = i < numel(s) && ((quote == '"' && s(i) == '\') || ...
            (quote == '''' && s(i) == '''' && s(i+1) == ''''));
        if isEscape
            i = i + 1;
            inside(i) = true;
        elseif s(i) == quote
            quote = '';
        end
    end
    i = i + 1;
end
end


function [value, nextIdx] = parseNode(lines, idx, indents)
% Dispatch to a block sequence or block mapping, based on whether the
% line at idx starts a sequence item (`-`) or a mapping key.
if startsWithDash(lines{idx})
    [value, nextIdx] = parseSequence(lines, idx, indents);
else
    [value, nextIdx] = parseMapping(lines, idx, indents);
end
end


function tf = startsWithDash(s)
tf = ~isempty(s) && (strcmp(s, '-') || (numel(s) >= 2 && s(1) == '-' && s(2) == ' '));
end


function [value, nextIdx] = parseMapping(lines, idx, indents)
% A sequence may have the same indent as the key it belongs to.
baseIndent = indents(idx);
value = struct();
while idx <= numel(lines) && indents(idx) == baseIndent && ~startsWithDash(lines{idx})
    [key, rest] = splitKeyValue(lines{idx});
    key = matlabFieldName(key);
    if isempty(rest)
        if idx+1 <= numel(lines) && (indents(idx+1) > baseIndent || ...
                (indents(idx+1) == baseIndent && startsWithDash(lines{idx+1})))
            [childVal, idx] = parseNode(lines, idx+1, indents);
        else
            childVal = [];
            idx = idx + 1;
        end
    else
        childVal = parseScalarOrFlow(rest);
        idx = idx + 1;
    end
    value.(key) = childVal;
end
nextIdx = idx;
end


function [value, nextIdx] = parseSequence(lines, idx, indents)
baseIndent = indents(idx);
items = {};
while idx <= numel(lines) && indents(idx) == baseIndent && startsWithDash(lines{idx})
    rest = strtrim(lines{idx}(2:end));
    if isempty(rest)
        if idx+1 <= numel(lines) && indents(idx+1) > baseIndent
            [itemVal, idx] = parseNode(lines, idx+1, indents);
        else
            itemVal = [];
            idx = idx + 1;
        end
    elseif startsMappingEntry(rest)
        % "- key: value" opens a mapping whose further keys are indented to the column of
        % the first key. The line is rewritten as if the key stood on its own line.
        offset = find(lines{idx}(2:end) ~= ' ', 1);
        lines{idx} = [repmat(' ', 1, offset) rest];
        indents(idx) = baseIndent + offset;
        [itemVal, idx] = parseMapping(lines, idx, indents);
    else
        itemVal = parseScalarOrFlow(rest);
        idx = idx + 1;
    end
    items{end+1,1} = itemVal; %#ok<AGROW>
end
value = items;
nextIdx = idx;
end


function tf = startsMappingEntry(s)
% True for text such as "key: value" or "key:", not for a quoted or flow scalar or for
% a scalar that holds a colon without a space after it (16:0, a URL).
tf = ~isempty(regexp(s, '^[^"''\[{#][^:]*:(\s|$)', 'once'));
end


function [key, rest] = splitKeyValue(line)
% Split "key: value" (or "key:") on the first colon that is followed by a space or ends the
% line, or on the first colon if there is no such colon (as in {"a":1}).
isColon = line == ':' & ~insideQuotes(line);
colonPos = find(isColon & [isspace(line(2:end)), true], 1);
if isempty(colonPos)
    colonPos = find(isColon, 1);
end
if isempty(colonPos)
    error('parseYAML:invalidLine', 'Expected "key: value" or "key:", got: %s', line);
end
key = strtrim(line(1:colonPos-1));
key = strrep(strrep(key, '"', ''), '''', '');
rest = strtrim(line(colonPos+1:end));
end


function value = parseScalarOrFlow(s)
s = strtrim(s);
if ~isempty(s) && s(1) == '{'
    value = parseFlowMap(s);
elseif ~isempty(s) && s(1) == '['
    value = parseFlowSeq(s);
else
    value = parseScalar(s);
end
end


function value = parseFlowMap(s)
inner = strtrim(s(2:end-1));
value = struct();
if isempty(inner)
    return
end
parts = splitTopLevel(inner, ',');
for i = 1:numel(parts)
    [key, rest] = splitKeyValue(parts{i});
    value.(matlabFieldName(key)) = parseScalarOrFlow(rest);
end
end


function value = parseFlowSeq(s)
inner = strtrim(s(2:end-1));
if isempty(inner)
    value = cell(0,1);
    return
end
parts = splitTopLevel(inner, ',');
value = cell(numel(parts), 1);
for i = 1:numel(parts)
    value{i} = parseScalarOrFlow(parts{i});
end
end


function parts = splitTopLevel(s, delim)
% Split s on delim, ignoring delim inside quotes or nested {}/[].
parts = {};
depth = 0;
last = 1;
for i = find(~insideQuotes(s))
    c = s(i);
    if c == '{' || c == '['
        depth = depth + 1;
    elseif c == '}' || c == ']'
        depth = depth - 1;
    elseif c == delim && depth == 0
        parts{end+1} = s(last:i-1);
        last = i + 1;
    end
end
parts{end+1} = s(last:end); %#ok<AGROW>
parts = strtrim(parts);
end


function value = parseScalar(s)
if isempty(s) || strcmp(s, '~') || strcmpi(s, 'null')
    value = [];
    return
end
if numel(s) >= 2 && ((s(1) == '"' && s(end) == '"') || (s(1) == '''' && s(end) == ''''))
    value = unescapeYAML(s(2:end-1), s(1));
    return
end
if strcmpi(s, 'true')
    value = true;
    return
end
if strcmpi(s, 'false')
    value = false;
    return
end
if ~isempty(regexp(s, '^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$', 'once'))
    value = str2double(s);
    return
end
if ~isempty(regexp(s, '^([+-]?\.(inf|Inf|INF)|\.(nan|NaN|NAN))$', 'once'))
    value = str2double(strrep(lower(s), '.', ''));
    return
end
value = s;
end


function name = matlabFieldName(key)
% Sanitise a YAML key into a valid MATLAB field name. Replaces non-
% alphanumeric characters with underscores; prefixes a digit-starting
% key with 'f_'.
name = regexprep(key, '[^A-Za-z0-9_]', '_');
if isempty(name) || ~isstrprop(name(1), 'alpha')
    name = ['f_' name];
end
end
