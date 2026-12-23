% Modified for RAVEN on 17 December 2026; the changes are listed in src/external/PolytopeSampler/README.md.
function check_output(o, N)
% Warn if sampling stopped early or the samples violate the constraints.
reasons = cellstr(o.terminateReason);
if any(ismember(reasons, {'maxTime', 'maxStep', 'memory', 'stepSize'}))
    warning('sample:terminate', ['Sampling stopped on %s before %i effective samples were reached ' ...
        '(%.0f effective samples after thinning, %i draws).'], strjoin(unique(reasons), ', '), N, sum(o.ess), sum(o.nDraws));
end

P = o.problem.original; S = o.samples;
tol = 1e-8;
% the samples are checked in blocks of columns, so that the temporary matrices stay small
nCol = size(S, 2); blockSize = 1000;
rEq = 0; scaleEq = 0; rIn = 0; scaleIn = 0; rBound = -Inf; maxS = 0;
for first = 1:blockSize:nCol
    B = S(:, first:min(first+blockSize-1, nCol));
    if ~isempty(P.Aeq)
        rEq = max(rEq, max(abs(P.Aeq * B - P.beq), [], 'all'));
        scaleEq = max(scaleEq, max(abs(P.Aeq) * abs(B) + abs(P.beq), [], 'all'));
    end
    if ~isempty(P.Aineq)
        rIn = max(rIn, max(P.Aineq * B - P.bineq, [], 'all'));
        scaleIn = max(scaleIn, max(abs(P.Aineq) * abs(B) + abs(P.bineq), [], 'all'));
    end
    rBound = max(rBound, max(max(P.lb - B, [], 'all'), max(B - P.ub, [], 'all'))); % Inf bounds give -Inf
    maxS = max(maxS, max(abs(B), [], 'all'));
end
if ~isempty(P.Aeq) && rEq > tol * (1 + scaleEq)
    warning('sample:residual', 'The samples violate Aeq x = beq by up to %.2e.', rEq);
end
if ~isempty(P.Aineq) && rIn > tol * (1 + scaleIn)
    warning('sample:residual', 'The samples violate Aineq x <= bineq by up to %.2e.', rIn);
end
if rBound > tol * (1 + maxS)
    warning('sample:residual', 'The samples violate lb <= x <= ub by up to %.2e.', rBound);
end
end
