function formula = formulaWrite(counts)
% formulaWrite  Write a struct of element counts as a formula; zero counts are left out.
%
% The order is C and H first, then the other elements alphabetically, R last.

names = fieldnames(counts);
names = names(cellfun(@(e) counts.(e) ~= 0, names));
first = intersect({'C', 'H'}, names, 'stable');
last = intersect({'R'}, names);
middle = sort(setdiff(names, [first; last']));
ordered = [first(:); middle(:); last(:)];
formula = '';
for i = 1:numel(ordered)
    n = counts.(ordered{i});
    if n < 0
        error('lipids:negativeCount', 'negative count for %s', ordered{i});
    end
    if n == 1
        formula = [formula ordered{i}]; %#ok<AGROW>
    else
        formula = [formula ordered{i} sprintf('%d', n)]; %#ok<AGROW>
    end
end
end
