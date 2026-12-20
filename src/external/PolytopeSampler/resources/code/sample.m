% Modified for RAVEN on 17 December 2026; the changes are listed in src/external/PolytopeSampler/README.md.
function o = sample(problem, N, opts)
%Input: a structure problem with the following fields
%  .Aineq
%  .bineq
%  .Aeq
%  .beq
%  .lb
%  .ub
%  .f
%  .df
%  .ddf
% describing a logconcave distribution given by
%   exp(-sum f_i(x_i))
%       over
%   {Aineq x <= bineq, Aeq x = beq, lb <= x <= ub}
% where f is given by a vector function of its first (df) and second (ddf)
% derivatives.
%
% Case 1: df is not defined
%   f(x) = 0.
% In this case, f, ddf must be empty. This is the uniform distribution. In
% this case the feasible region must be bounded.
%
% Case 2: df is a vector
%   f_i(x_i) = df_i x_i.
% In this case, f, ddf must be empty.
%
% Case 3: df is a function handle
%   f need to be defined as a function handle.
%   df need to be the derivative of f
%   ddf is optional. Providing ddf could improve the mixing time.
%
% N - number of independent samples 
%
% opts - sampling options
%
%Output:
% o - a structure containing the following properties:
%   samples - a cell of dim x N vectors containing each chain of samples
%   prepareTime - time to pre-process the input (including find interior
%                 point, remove redundant constraints, reduce dimension)
%   sampleTime - total sampling time in seconds (sum over all workers)
%   terminate - why each worker stopped: 1 = enough effective samples,
%               2 = maxTime, maxStep or memory limit reached, 3 = step size
%               too small, < 0 = stopped because another worker stopped
%   terminateReason - the same as text ('samples', 'maxTime', 'maxStep',
%                     'memory', 'stepSize' or 'other worker')
%   nDraws - number of draws of each chain (columns of samples come in
%            consecutive blocks of this length)
%   ess - effective sample size of each chain after thinning (smallest over
%         all coordinates)
%   opts - the options used. opts.seed is the seed; if none was given, a new
%          one is drawn from the clock and the process id (so that unseeded
%          runs differ between MATLAB sessions) without using the global
%          random stream of the caller.
%   A warning is given if the sampler stopped before reaching the
%   requested number of effective samples or if a sample violates the constraints.
t = tic;

%% Initialize parameters
if (nargin <= 2)
    opts = default_options();
else
    opts = Setfield(default_options(), opts);
end
opts.startTime = t;


%% Presolve
if isempty(opts.seed)
    % a seed from the clock and the process, drawn without using the global random stream
    opts.seed = shuffleSeed();
end
if ~(isnumeric(opts.seed) && isscalar(opts.seed) && opts.seed >= 0 && opts.seed == floor(opts.seed) && opts.seed < 2^32)
    error('sample:seed', 'opts.seed must be a non-negative integer below 2^32.');
end
% the samplers set their own random stream (a Threefry substream of the seed); the caller's stream is restored on exit
callerStream = RandStream.getGlobalStream;
callerState = callerStream.State;
restoreStream = onCleanup(@() restoreCallerStream(callerStream, callerState));

if ischar(opts.logging) || isstring(opts.logging) % logging for Polytope
    fid = fopen(opts.logging, 'a');
    opts.presolve.logFunc = @(tag, msg) fprintf(fid, '%s', msg);
elseif ~isempty(opts.logging)
    opts.presolve.logFunc = opts.logging;
else
    opts.presolve.logFunc = @(tag, msg) 0;
end

polytope = Polytope(problem, opts);

if ischar(opts.logging) || isstring(opts.logging)
    fclose(fid);
end

prepareTime = toc(t);


%% Check the trivial case
if polytope.n == 0
    warning('The domain consists only a single point.');
    o = struct;
    o.prepareTime = prepareTime;
    o.sampleTime = 0;
    o.problem = polytope;
    o.samples = polytope.y; % T has no columns, so the only point is y
    o.terminate = 1;
    o.terminateReason = 'samples';
    o.nDraws = 1;
    return
end

%% Set up workers if nWorkers ~= 1
if opts.nWorkers ~= 1 && ~isempty(ver('parallel'))
    % create pool with size nWorkers
    p = gcp('nocreate');
    if isempty(p)
        if opts.nWorkers ~= Inf
            p = parpool(opts.nWorkers);
        else
            p = parpool();
        end
    elseif opts.nWorkers ~= Inf && p.NumWorkers ~= opts.nWorkers
        delete(p);
        p = parpool(opts.nWorkers);
    end
    opts.nWorkers = p.NumWorkers;
    opts.N = N;
    
    spmd(opts.nWorkers)
        if opts.profiling
            mpiprofile on
		  end
		
        s = Sampler(polytope, opts);
        while s.terminate == 0
            s.step();
        end
        s.finalize();
        workerOutput = s.output;
        
        if opts.profiling
            mpiprofile viewer
        end
    end
    
    o = struct;
    o.workerOutput = cell(opts.nWorkers, 1);
    o.sampleTime = 0;
    o.terminate = zeros(1, opts.nWorkers);
    o.terminateReason = cell(1, opts.nWorkers);
    for i = 1:opts.nWorkers
        o.workerOutput{i} = workerOutput{i};
        o.sampleTime = o.sampleTime + o.workerOutput{i}.sampleTime;
        o.terminate(i) = o.workerOutput{i}.terminate;
        o.terminateReason{i} = o.workerOutput{i}.terminateReason;
    end
    
    if ~opts.rawOutput
        o.chains = o.workerOutput{1}.chains;
        o.nDraws = o.workerOutput{1}.nDraws;
        o.ess = o.workerOutput{1}.ess;
        for i = 2:opts.nWorkers
            o.chains = [o.chains o.workerOutput{i}.chains];
            o.nDraws = [o.nDraws o.workerOutput{i}.nDraws];
            o.ess = [o.ess o.workerOutput{i}.ess];
            o.workerOutput{i}.chains = [];
        end
    end
else
    opts.N = N;
	
    if opts.profiling
        profile on
    end
    
    s = Sampler(polytope, opts);
    while s.terminate == 0
        s.step();
    end
    s.finalize();
    o = s.output;
    
    if opts.profiling
        profile report
    end
end
o.problem = polytope;
o.opts = opts;
o.prepareTime = prepareTime;
if ~opts.rawOutput
    o.samples = o.chains;
    o = rmfield(o, 'chains');
    o.summary = summary(o);
    check_output(o, N);
end

function seed = shuffleSeed()
% A seed from the clock and the process id. The global random stream is not used,
% so that fresh MATLAB sessions (which start with the same global stream) draw
% different seeds, and the stream of the caller is not advanced.
pid = 0;
try
    pid = feature('getpid');
catch
end
stream = RandStream('twister', 'Seed', 'shuffle');
seed = mod(randi(stream, 2^31) + 7919*pid, 2^31);

function restoreCallerStream(stream, state)
% the global stream of the caller, in the state it had when sample was called
RandStream.setGlobalStream(stream);
stream.State = state;

% Setfield(obj, source): obj holds the default values; the fields of source replace them
function obj = Setfield(obj, source)
    key = fieldnames(obj);
    for i = 1:length(key)
        if isfield(source, key{i}) || isprop(source, key{i})
            obj.(key{i}) = source.(key{i});
        end
    end
    
    if isstruct(obj)
        key = fieldnames(source);
        for i = 1:length(key)
            obj.(key{i}) = source.(key{i});
        end
    end
