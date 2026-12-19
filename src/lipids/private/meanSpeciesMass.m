function mw = meanSpeciesMass(counts, labels, fraction)
% Mass of the class formula without R plus one mean R per acyl position.
meanR = 0;
for i = 1:numel(labels)
    n = sscanf(labels{i}, '%d:%d');   % the alkyl part R of C:D is C(C-1) H(2(C-1)+1-2D)
    meanR = meanR + fraction(i) * formulaMass(struct('C', n(1) - 1, 'H', 2 * (n(1) - 1) + 1 - 2 * n(2)));
end
nR = 0;
if isfield(counts, 'R')
    nR = counts.R;
end
mw = formulaMass(counts) + nR * meanR;
end
