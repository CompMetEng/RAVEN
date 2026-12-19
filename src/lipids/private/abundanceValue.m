function value = abundanceValue(table, key, condition)
% abundanceValue  Value of a class or chain in a condition, or NaN if the table has none.
%
% table is the struct array classAbundance or chainAbundance of readLipidConfig.
pick = strcmp({table.key}, key) & strcmp({table.condition}, condition);
if any(pick)
    value = table(find(pick, 1)).value;
else
    value = NaN;
end
end
