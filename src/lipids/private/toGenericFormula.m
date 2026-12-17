function generic = toGenericFormula(formula, chains)
% toGenericFormula  Replace the alkyl part of each chain in a formula by one R.
counts = formulaCounts(formula);
for i = 1:numel(chains)
    r = acylR(chains{i});
    counts = addCount(counts, 'C', -r.C);
    counts = addCount(counts, 'H', -r.H);
    counts = addCount(counts, 'R', 1);
end
generic = formulaWrite(counts);
end
