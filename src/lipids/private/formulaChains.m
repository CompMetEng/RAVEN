function out = formulaChains(formula, chains, mode)
% formulaChains  Replace the alkyl part of each chain in a formula by one R, or the reverse.
%
% The acyl group is R-CO-; the alkyl part R of a chain with C carbons and D double bonds is
% C(C-1) H(2(C-1)+1-2D).
%
% Parameters
% ----------
% formula : char
%     formula of the species ('generic' mode) or of the class with its R groups ('specific').
% chains : cell
%     the chain labels such as '16:0', one per R group.
% mode : char
%     'generic' replaces the alkyl part of each chain by one R, 'specific' replaces one R per
%     chain by the alkyl part of that chain.
%
% Returns
% -------
% out : char
%     the new formula, in the order C, H, other elements alphabetically, R.

counts = formulaCounts(formula);
if strcmp(mode, 'specific')
    nR = 0;
    if isfield(counts, 'R')
        nR = counts.R;
    end
    if nR ~= numel(chains)
        error('lipids:chainCount', '%s has %d R groups, %d chains given', formula, nR, numel(chains));
    end
    direction = 1;
else
    direction = -1;
end
for i = 1:numel(chains)
    r = acylR(chains{i});
    counts = addCount(counts, 'C', direction * r.C);
    counts = addCount(counts, 'H', direction * r.H);
    counts = addCount(counts, 'R', -direction);
end
out = formulaWrite(counts);
end

function counts = acylR(label)
% acylR  Element counts of the alkyl part R of an acyl chain given as 'C:D', for example '16:0'.
%
% The acyl group is R-CO-; R of a chain with C carbons and D double bonds is
% C(C-1) H(2(C-1)+1-2D).

parts = sscanf(label, '%d:%d');
counts = struct('C', parts(1) - 1, 'H', 2 * (parts(1) - 1) + 1 - 2 * parts(2));
end

function counts = addCount(counts, element, n)
% addCount  Add n atoms of an element to a struct of element counts.
if isfield(counts, element)
    counts.(element) = counts.(element) + n;
else
    counts.(element) = n;
end
end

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
