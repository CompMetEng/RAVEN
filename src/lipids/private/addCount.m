function counts = addCount(counts, element, n)
% addCount  Add n atoms of an element to a struct of element counts.
if isfield(counts, element)
    counts.(element) = counts.(element) + n;
else
    counts.(element) = n;
end
end
