function cols = selectCRHMCDraws(nDraws, nSamples)
% selectCRHMCDraws  Choose the columns to return from the draws of several chains.
%
% The chains made nDraws draws each, and their columns are concatenated in
% chain order (as in the samples of the sampler). If there are more than
% nSamples draws, exactly nSamples columns are chosen: a chain that made
% fewer draws than its share returns all of its draws, and the other chains
% share the rest, so that their numbers differ by at most one (a chain later
% in the order of the draws gets the larger number when the chains made the
% same number of draws). When nSamples is below the number of chains, only
% some chains contribute. Within a chain the draws are evenly spaced and in
% draw order.
%
% Parameters
% ----------
% nDraws : double
%     number of draws of each chain.
% nSamples : double
%     number of columns to return.
%
% Returns
% -------
% cols : double
%     row vector of column indices, in increasing order. It is 1:sum(nDraws)
%     if there are at most nSamples draws.
total = sum(nDraws);
if total <= nSamples
    cols = 1:total;
    return
end
[~, order] = sort(nDraws, 'ascend');
quota = zeros(size(nDraws));
remaining = nSamples;
for k = 1:numel(order)
    c = order(k);
    quota(c) = min(nDraws(c), floor(remaining / (numel(order) - k + 1)));
    remaining = remaining - quota(c);
end
edges = [0, cumsum(nDraws)];
cols = zeros(1, nSamples);
pos = 0;
for c = 1:numel(nDraws)
    q = quota(c);
    if q > 0
        cols(pos+1:pos+q) = edges(c) + floor(((1:q) - 0.5) * nDraws(c) / q) + 1;
        pos = pos + q;
    end
end
cols = cols(1:pos);
end
