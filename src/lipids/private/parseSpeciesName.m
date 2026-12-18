function parsed = parseSpeciesName(name)
% parseSpeciesName  Split a species name with a chain annotation into class, style and chains.
%
% 'phosphatidylcholine (1-16:0, 2-18:1, 4-16:1)' gives the class 'phosphatidylcholine', the
% style 'positional' and the chains {'16:0','18:1','','16:1'}; '1-monoglyceride (16:0)' gives
% the style 'single' and the chains {'16:0'}.
%
% Parameters
% ----------
% name : char
%     metabolite name.
%
% Returns
% -------
% parsed : struct
%     struct with the fields cls, style and chains, or [] when the name has no chain
%     annotation.

parsed = [];
tokens = regexp(name, '^(.*?)\s*\(([^()]*\d+:\d+[^()]*)\)$', 'tokens', 'once');
if isempty(tokens)
    return;
end
parts = strtrim(strsplit(tokens{2}, ','));
if numel(parts) == 1 && ~isempty(regexp(parts{1}, '^\d+:\d+$', 'once'))
    parsed = struct('cls', tokens{1}, 'style', 'single', 'chains', {parts});
    return;
end
positions = zeros(1, numel(parts));
labels = cell(1, numel(parts));
for i = 1:numel(parts)
    p = regexp(parts{i}, '^(\d+)-(\d+:\d+)$', 'tokens', 'once');
    if isempty(p)
        return;
    end
    positions(i) = str2double(p{1});
    labels{i} = p{2};
end
chains = repmat({''}, 1, max(positions));
chains(positions) = labels;
parsed = struct('cls', tokens{1}, 'style', 'positional', 'chains', {chains});
end
