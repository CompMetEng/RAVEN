function code = chainCode(chains, config)
% chainCode  Id code of a chain configuration, for example {'16:0','18:1'} gives '160_181'.
%
% An unoccupied position gives '0'. A chain takes the code of its entry in the config when it
% has one, otherwise two digits for the carbons and the number of double bonds.

parts = cell(1, numel(chains));
for i = 1:numel(chains)
    label = chains{i};
    if isempty(label)
        parts{i} = '0';
        continue;
    end
    k = find(strcmp({config.chains.label}, label), 1);
    if ~isempty(k) && ~isempty(config.chains(k).code)
        parts{i} = config.chains(k).code;
    else
        n = sscanf(label, '%d:%d');
        parts{i} = sprintf('%02d%d', n(1), n(2));
    end
end
code = strjoin(parts, '_');
end
