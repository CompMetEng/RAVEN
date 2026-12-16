function T = aggregate_chains(outDir, fvaFile, minWidth, tag, refFile)
% aggregate_chains  Effective sample size, R-hat and agreement of the chains of one run.
%
% Parameters
% ----------
% outDir : char
%     folder with chain_<tag><id>.mat files from run_chain.
% fvaFile : char
%     .mat file from prepare_fva (selects the coordinates that were sampled).
% minWidth : double
%     only reactions with an FVA range of at least this width are summarised
%     (use the fixedWidthTol of the run).
% tag : char
%     file name label of the run (default '').
% refFile : char
%     optional .mat file with `s` (nRxns-by-n samples of another sampler, for
%     example PolytopeSamplerMatlab) to compare means and standard deviations with.
%
% Returns
% -------
% T : table
%     one row of summary numbers; it is also printed and saved to
%     outDir/summary_<tag>.csv.
%
% Chains with a recorded failure file or a zero acceptance rate are listed and
% excluded from the statistics.

if nargin < 4; tag = ''; end
if nargin < 5; refFile = ''; end
L = load(fvaFile, 'allowedBounds');
w = L.allowedBounds(:, 2) - L.allowedBounds(:, 1);
fr = find(w >= minWidth);
files = dir(fullfile(outDir, sprintf('chain_%s*.mat', tag)));
X = {}; secs = []; steps = []; accs = []; ids = [];
for i = 1:numel(files)
    C = load(fullfile(files(i).folder, files(i).name));
    if C.info.acceptRate < 0.05
        fprintf('excluded %s: acceptance %.3f\n', files(i).name, C.info.acceptRate);
        continue;
    end
    X{end+1} = double(C.samples(fr, :)); %#ok<AGROW>
    secs(end+1) = C.seconds; steps(end+1) = C.info.stepSize; accs(end+1) = C.info.acceptRate; %#ok<AGROW>
    ids(end+1) = C.args.chainId; %#ok<AGROW>
end
nC = numel(X);
nf = numel(fr);
nS = min(cellfun(@(x) size(x, 2), X));
nS = 2 * floor(nS / 2);
ess = zeros(nf, 1);
for c = 1:nC
    ess = ess + essChain(X{c}(:, 1:nS));
end
H = zeros(nf, nS/2, 2*nC);
for c = 1:nC
    H(:, :, 2*c-1) = X{c}(:, 1:nS/2);
    H(:, :, 2*c)   = X{c}(:, nS/2+1:nS);
end
n = nS / 2;
mu = squeeze(mean(H, 2));
W = mean(squeeze(var(H, 0, 2)), 2);
B = n * var(mu, 0, 2);
rhat = sqrt(((n-1)/n * W + B/n) ./ max(W, realmin));
rhat(W < 1e-14) = 1;
totalSeconds = sum(secs);
T = table(nC, nS, nf, min(ess), prctile(ess, 5), median(ess), ...
    min(ess)/totalSeconds, median(ess)/totalSeconds, max(rhat), median(rhat), sum(rhat > 1.1), ...
    median(steps), median(accs), ...
    'VariableNames', {'chains','samplesPerChain','coordinates','essMin','ess5pct','essMedian', ...
    'essMinPerCpuSecond','essMedianPerCpuSecond','rhatMax','rhatMedian','nRhatAbove1p1', ...
    'stepMedian','acceptMedian'});
if ~isempty(refFile)
    R = load(refFile, 's');
    Rs = R.s(fr, :);
    P = cell2mat(cellfun(@(x) x(:, 1:nS), X, 'UniformOutput', false));
    sr = std(Rs, 0, 2); ok = sr > 1e-8;
    z = abs(mean(P, 2) - mean(Rs, 2)) ./ sr;
    T.meanDiffMedianSd = median(z(ok));
    T.meanDiff95pctSd = prctile(z(ok), 95);
    ratio = std(P, 0, 2) ./ sr;
    T.sdRatioMedian = median(ratio(ok));
    T.sdRatio5pct = prctile(ratio(ok), 5);
    T.sdRatio95pct = prctile(ratio(ok), 95);
end
disp(T);
writetable(T, fullfile(outDir, sprintf('summary_%s.csv', tag)));
end

function e = essChain(X)
% Effective sample size of every row (Geyer's initial positive sequence).
[n, N] = size(X);
X = X - mean(X, 2);
f = fft(X, 2*N, 2);
ac = real(ifft(f .* conj(f), [], 2));
ac = ac(:, 1:N) ./ ac(:, 1);
e = zeros(n, 1);
for i = 1:n
    a = ac(i, :);
    if ~isfinite(a(1)); e(i) = N; continue; end
    s = 0;
    for k = 2:2:N-1
        pr = a(k) + a(k+1);
        if pr < 0; break; end
        s = s + pr;
    end
    tau = max(1 + 2*s, 1/log10(N));
    e(i) = N / tau;
end
end
