function name = speciesName(cls, chains)
% speciesName  Default name of a species of a class with the single or positional name style.
%
% Parameters
% ----------
% cls : struct
%     element of config.classes.
% chains : cell
%     chain labels by position, '' for an unoccupied position.

occupied = chains(~cellfun(@isempty, chains));
if strcmp(cls.nameStyle, 'single')
    name = sprintf('%s (%s)', cls.name, occupied{1});
elseif strcmp(cls.nameStyle, 'positional')
    parts = cell(1, numel(occupied));
    k = 0;
    for i = 1:numel(chains)
        if ~isempty(chains{i})
            k = k + 1;
            parts{k} = sprintf('%d-%s', i, chains{i});
        end
    end
    name = sprintf('%s (%s)', cls.name, strjoin(parts, ', '));
else
    error('lipids:noDefaultName', 'class ''%s'' has no default species name', cls.name);
end
end
