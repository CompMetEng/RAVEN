function counts = formulaCounts(formula)
% formulaCounts  Element counts of a chemical formula, including the R group.
%
% Parameters
% ----------
% formula : char
%     formula such as 'C10H18NO8PR2'. An empty formula gives no counts.
%
% Returns
% -------
% counts : struct
%     one field per element, with the number of atoms.

counts = struct();
if isempty(formula)
    return;
end
tokens = regexp(formula, '([A-Z][a-z]?)(\d*)', 'tokens');
if isempty(tokens) || ~strcmp(strjoin(cellfun(@(t) [t{1} t{2}], tokens, ...
        'UniformOutput', false), ''), formula)
    error('lipids:badFormula', 'cannot parse formula ''%s''', formula);
end
for i = 1:numel(tokens)
    n = 1;
    if ~isempty(tokens{i}{2})
        n = str2double(tokens{i}{2});
    end
    counts = addCount(counts, tokens{i}{1}, n);
end
end

function counts = addCount(counts, element, n)
% addCount  Add n atoms of an element to a struct of element counts.
if isfield(counts, element)
    counts.(element) = counts.(element) + n;
else
    counts.(element) = n;
end
end
