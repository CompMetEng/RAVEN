function tf = chainsCompatible(x, y)
% chainsCompatible  Whether the configuration with fewer chains keeps its chains at their
% positions in the other one.
if nnz(~cellfun(@isempty, x)) > nnz(~cellfun(@isempty, y))
    [x, y] = deal(y, x);
end
tf = true;
for i = 1:numel(x)
    if ~isempty(x{i}) && (i > numel(y) || ~strcmp(y{i}, x{i}))
        tf = false;
        return;
    end
end
end
