% Modified for RAVEN on 17 December 2026; the changes are listed in src/external/PolytopeSampler/README.md.
function [rhat_val] = rhat(x, n)
%rhat_val = rhat(x, n)
%compute the split R-hat of each parameter in the matrix x
%
%Input:
% x - a dim x N matrix. The columns are the draws of the chains, one chain
%     after the other.
% n - a vector with the number of draws of each chain, sum(n) = N.
%     Default: x is a single chain.
%
%Output:
% rhat_val - a dim x 1 vector where rhat_val(i) is the split R-hat of x(i,:).
%            Every chain is split in two halves, which are treated as
%            separate chains of equal length (Gelman et al., Bayesian Data
%            Analysis, 3rd edition, Section 11.4). All chains are cut to
%            the length 2L of the shortest chain with at least 4 draws, and
%            chains with fewer draws are left out. NaN if fewer than two
%            chains remain (one chain is split in its two halves).

if nargin < 2, n = size(x, 2); end
start = [0 cumsum(n(1:end-1))];
keep = n >= 4; % a chain needs two halves of at least 2 draws
if nnz(keep) < 2 && ~(nnz(keep) == 1 && numel(n) == 1)
    rhat_val = NaN(size(x, 1), 1);
    return;
end
start = start(keep); n = n(keep);
L = floor(min(n) / 2); % draws per half chain; every chain is cut to its first 2L draws
m = 2 * numel(n);
mu = zeros(size(x, 1), m);
v = zeros(size(x, 1), m);
for c = 1:numel(n)
    for h = 1:2
        y = x(:, start(c) + (h-1)*L + (1:L));
        mu(:, 2*c-2+h) = mean(y, 2);
        v(:, 2*c-2+h) = var(y, 0, 2);
    end
end

W = mean(v, 2);
B = L * var(mu, 0, 2);
rhat_val = sqrt(((L-1)/L * W + B/L) ./ W);
% a coordinate that is constant up to rounding has R-hat 1
scale = 1e-12 * (1 + abs(mean(mu, 2)));
rhat_val(sqrt(W) <= scale & sqrt(B/L) <= scale) = 1;
end
