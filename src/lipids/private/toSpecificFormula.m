function specific = toSpecificFormula(generic, chains)
% toSpecificFormula  Replace one R per chain in a generic formula by the alkyl part of that chain.
counts = formulaCounts(generic);
nR = 0;
if isfield(counts, 'R')
    nR = counts.R;
end
if nR ~= numel(chains)
    error('lipids:chainCount', '%s has %d R groups, %d chains given', generic, nR, numel(chains));
end
for i = 1:numel(chains)
    r = acylR(chains{i});
    counts = addCount(counts, 'C', r.C);
    counts = addCount(counts, 'H', r.H);
    counts = addCount(counts, 'R', -1);
end
specific = formulaWrite(counts);
end
