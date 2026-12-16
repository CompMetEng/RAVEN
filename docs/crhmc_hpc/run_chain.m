function run_chain(modelFile, fvaFile, chainId, nSamples, nBurnin, fixedWidthTol, outDir, varargin)
% run_chain  One CRHMC chain of a model, saved to outDir/chain_<id>.mat.
%
% Every chain starts from the same point and uses the seed chainId, so the
% chains are independent and reproducible.
%
% Parameters
% ----------
% modelFile : char
%     path of a .yml model or a .mat file with a variable `model`.
% fvaFile : char
%     .mat file from prepare_fva.
% chainId : double
%     chain number; also the random seed.
% nSamples : double
%     recorded samples (one per trajectory).
% nBurnin : double
%     burn-in iterations, in which the step size is tuned.
% fixedWidthTol : double
%     reactions with a flux range narrower than this are fixed (see sampleCRHMC).
% outDir : char
%     output folder.
%
% Name-Value Arguments
% --------------------
% 'nSketch' : double
%     number of leverage-score probes (default 0, exact).
% 'tag' : char
%     label added to the output file name (default '').
%
% Output
% ------
% chain_<tag><id>.mat with `samples` (single precision, nRxns-by-nSamples),
% `info` (sampleCRHMC info), `seconds` (wall time of sampleCRHMC), `args`.
% If sampleCRHMC raises an error, the file `failed_<tag><id>.txt` holds the message.

p = inputParser;
addParameter(p, 'nSketch', 0);
addParameter(p, 'tag', '');
parse(p, varargin{:});
tag = p.Results.tag;

setup_paths();
nThreads = str2double(getenv('SLURM_CPUS_PER_TASK'));
if ~isnan(nThreads)
    maxNumCompThreads(nThreads);
end
if ~exist(outDir, 'dir'); mkdir(outDir); end
model = load_model(modelFile);
L = load(fvaFile, 'allowedBounds');
args = struct('chainId', chainId, 'nSamples', nSamples, 'nBurnin', nBurnin, ...
    'fixedWidthTol', fixedWidthTol, 'nSketch', p.Results.nSketch, 'tag', tag);
tic;
try
    [s, info] = sampleCRHMC(model, nSamples, 1, nBurnin, chainId, fixedWidthTol, ...
        p.Results.nSketch, L.allowedBounds, false);
catch err
    fid = fopen(fullfile(outDir, sprintf('failed_%s%d.txt', tag, chainId)), 'w');
    fprintf(fid, '%s\n%s\n', err.identifier, err.message);
    fclose(fid);
    rethrow(err);
end
seconds = toc;
samples = single(s); %#ok<NASGU>
save(fullfile(outDir, sprintf('chain_%s%d.mat', tag, chainId)), 'samples', 'info', 'seconds', 'args', '-v7.3');
fprintf('chain %d: %.1f s, step %.3f, acceptance %.2f, failed solves %.3f, %d dimensions\n', ...
    chainId, seconds, info.stepSize, info.acceptRate, info.failRate, info.nDimensions);
end
