function res = optimizeProb(prob,varargin)
% optimizeProb  Optimise an LP or MILP formulated in COBRA terms.
%
% Parameters
% ----------
% prob : struct
%     COBRA-style problem struct of an LP or MILP to be optimised.
%
% Name-Value Arguments
% --------------------
% params : struct
%     solver-specific parameters. In addition to solver parameters, the
%     field "maxRatio" can be set to a finite number > 1 for numerical
%     conditioning: before solving an LP, any column whose coefficients
%     span more than maxRatio is split with auxiliary metabolites and
%     variables, which preserves the feasible region. See
%     splitProbForConditioning. The field is removed before the parameters
%     are passed to the solver, and is ignored for MILPs.
% verbose : logical
%     if true, MILP progress is shown (default true).
%
% Returns
% -------
% res : struct
%     the output structure from the selected solver RAVENSOLVER (COBRA
%     style). In addition to the fields set by the solver, the logical field
%     "hitTimeLimit" is true if the solver stopped because it reached its
%     time limit. The solution in res is then either absent or not proven
%     optimal.
%
% Notes
% -----
% MILPs can be solved with GLPK, either RAVEN's GLPK interface ('glpk') or
% the COBRA Toolbox's GLPK interface ('cobra' with GLPK as its MILP solver).
% The RAVEN:glpkMILP warning then states that GLPK works for small problems
% and that Gurobi is much faster and more reliable for larger ones (such as
% ftINIT or getMinNrFluxes on genome-scale models).
%
% See also
% --------
% splitProbForConditioning

p=parseRAVENargs(varargin, {'params',[]; 'verbose',true});
params=p.params;
if isempty(params)
    params=struct();
end
verbose=p.verbose;

%Set as global variable for speed improvement if optimizeProb is run many times
global RAVENSOLVER;
%CBT_MILP_SOLVER is a COBRA Toolbox global, set by changeCobraSolver, and
%has to be declared as such to be readable in the MILP check below
global CBT_MILP_SOLVER;
if isempty(RAVENSOLVER)
    if(~ispref('RAVEN','solver'))
        % No solver is stored: HiGHS is the default (its MEX interface is downloaded if needed)
        try
            setRavenSolver('highs');
        catch ME
            error('RAVEN:badInput', '%s', ['RAVEN solver not defined and the default solver HiGHS is not available (' ME.message '). Try using setRavenSolver(''solver'').']);
        end
        RAVENSOLVER = getpref('RAVEN','solver');
    else
        RAVENSOLVER = getpref('RAVEN','solver');
        if ~solverInterfaceFound(RAVENSOLVER)
            bad = RAVENSOLVER;
            RAVENSOLVER = '';
            error('RAVEN:badInput', ['The stored RAVEN solver ''%s'' cannot be used because its interface ' ...
                'is not on the MATLAB path. Run checkRaven to test the solvers, or select another solver ' ...
                'with setRavenSolver.'], bad);
        end
    end
end
solver=RAVENSOLVER;
if ~all(lower(prob.vartype) == 'c')
    milp=true;
    if strcmp(solver,'glpk') || (strcmp(solver,'cobra') && strcmp(CBT_MILP_SOLVER,'glpk'))
        warning('RAVEN:glpkMILP', ['Solving a MILP with GLPK. This works for small ' ...
            'problems, but for larger problems Gurobi is much faster and more reliable; ' ...
            'select it with setRavenSolver(''gurobi''). Silence this warning with ' ...
            'warning(''off'',''RAVEN:glpkMILP'').'])
    end
else
    milp=false;
end

%% Define default parameters, which will then be used to make solver-
% specific solverparams structures
% The feasibility tolerance of 1e-9 makes GLPK 5.0 stop with an error on
% yeast-GEM; 1e-8 solves the LPs of yeast-GEM, ecYeastGEM and Human-GEM with
% GLPK, HiGHS and Gurobi
defaultparams.feasTol        = 1e-8;
defaultparams.optTol         = 1e-9;
defaultparams.objTol         = 1e-6;
defaultparams.timeLimit      = 1000;
%defaultparams.iterationLimit = 1000;
defaultparams.intTol         = 1e-12;
defaultparams.relMipGapTol   = 1e-12;
defaultparams.absMipGapTol   = 1e-12;
if milp
    defaultparams.MIPGap     = 1e-12;
    defaultparams.Seed       = 1;
end

%% Optionally improve numerical conditioning before solving. This is opt-in
% through params.maxRatio and only applied to LPs. Columns whose coefficients
% span more than maxRatio are split via auxiliary metabolites/variables, which
% preserves the feasible region but reduces the spread within each column. The
% added rows/columns are stripped from the result further down.
condApplied = false;
if isfield(params,'maxRatio')
    maxRatio = params.maxRatio;
    params   = rmfield(params,'maxRatio');
    if ~milp && isnumeric(maxRatio) && isscalar(maxRatio) && isfinite(maxRatio) && maxRatio>1
        [prob, condInfo] = splitProbForConditioning(prob, maxRatio);
        condApplied = condInfo.applied;
    end
end

res.obj=[];
switch solver
    %% Use whatever solver is set by COBRA Toolbox changeCobraSolver
    case 'cobra'
        if milp
            cparams=struct('timeLimit',1e9,'printLevel',0,'intTol',1e-6,'relMipGapTol',1e-9);
            cparams=structUpdate(cparams,params);
            res=solveCobraMILP(prob,cparams);
        else
            res=solveCobraLP(prob);
        end
        %% Use Gurobi in a MATLAB environment
    case 'gurobi'
        if milp
            if verbose
                solverparams.OutputFlag = 1;
            else
                solverparams.OutputFlag = 0;
            end
            solverparams.IntFeasTol = 10^-9; %min val for gurobi
            solverparams.MIPGap = defaultparams.MIPGap;
            solverparams.Seed = defaultparams.Seed;
        else
            solverparams.OutputFlag = 0;
        end
        solverparams.DisplayInterval= 1; % Level of verbosity
        solverparams.TimeLimit      = defaultparams.timeLimit;
        solverparams.FeasibilityTol = defaultparams.feasTol;
        solverparams.OptimalityTol  = defaultparams.optTol;
        solverparams.Presolve       = 2;
        % getCurrentTask requires the Parallel Computing Toolbox; without it
        % the call itself errors, so guard it rather than requiring the
        % toolbox for every gurobi solve.
        if exist('getCurrentTask','file') && ~isempty(getCurrentTask) % If run in parallel, then one thread per gurobi
            solverparams.Threads=1;
        end
        solverparams = structUpdate(solverparams,params);

        % Restructering problem according to gurobi format
        if isfield(prob, 'csense')
            prob.sense = renameparams(prob.csense, {'L','G','E'}, {'<','>','='});
            prob = rmfield(prob, {'csense'});
        end
        % gurobi minimises unless told otherwise, so an absent osense means
        % minimisation; osense is also needed below to sign the duals
        osense = 1;
        if isfield(prob, 'osense')
            osense = prob.osense;
            if osense < 0
                prob.modelsense = 'max';
            else
                prob.modelsense = 'min';
            end
            prob = rmfield(prob, {'osense'});
        end
        [prob.obj, prob.rhs, prob.vtype] = deal(prob.c, prob.b, prob.vartype);
        prob = rmfield(prob, {'c','b','vartype'});

        resG = gurobi(prob,solverparams);

        % Name output fields the same as COBRA does. Every field below is
        % optional in the gurobi result: which ones are present depends on
        % the status and on the method gurobi chose (a barrier solve returns
        % no simplex basis, for instance). They are therefore read
        % individually rather than under one try/catch, which would have
        % reported a missing basis on an optimal solve as "infeasible".
        res.origStat = resG.status;
        if isfield(resG,'x')
            res.full = resG.x;
        end
        if isfield(resG,'objval')
            res.obj = resG.objval;
        end
        if isfield(resG,'pi') && isfield(resG,'rc')
            res.dual     = -resG.pi*osense;
            res.rcost    = -resG.rc*osense;
        end
        if milp && strcmp(resG.status, 'TIME_LIMIT') && isfield(resG,'x') && isfield(resG,'objval')
            % An incumbent was found before the time limit. It is usable but
            % not proven optimal, so it is reported as feasible rather than
            % optimal; callers that must not act on a suboptimal MILP
            % solution (getMinNrFluxes, solveLP) key on that distinction.
            resG.status = 'SUBOPTIMAL';
        end
        switch resG.status
            case 'OPTIMAL'
                res.stat = 1;
            case {'UNBOUNDED','SUBOPTIMAL'}
                res.stat = 2;
            otherwise
                res.stat = 0;
        end
        if ~milp
            if isfield(resG,'vbasis')
                res.vbasis = resG.vbasis;
            end
            if isfield(resG,'cbasis')
                res.cbasis = resG.cbasis;
            end
        elseif isfield(resG,'mipgap')
            res.mipgap = resG.mipgap;
        end
        if res.stat>0 && ~isfield(res,'full')
            % A status that claims a solution without returning one
            res.stat = 0;
        end
        %% Use GLPK using the RAVEN-provided MEX interface
    case 'glpk'
        solverparams.scale   = 1; % Auto scaling
        %solverparams.tmlim   = defaultparams.timeLimit;
        solverparams.tolbnd  = defaultparams.feasTol;
        solverparams.toldj   = defaultparams.optTol;
        solverparams.tolint  = defaultparams.intTol;
        solverparams.tolobj  = defaultparams.objTol;
        solverparams.msglev  = 0; % Level of verbosity
        if milp
            solverparams.tmlim = defaultparams.timeLimit; % seconds
        end
        solverparams = structUpdate(solverparams,params);

        prob.csense = renameparams(prob.csense, {'L','G','E'}, {'U','L','S'});

        % Ensure that RAVEN glpk binary is used, return to original
        % directory afterwards
        [ravenDir,currDir]=findRAVENroot();
        if ~isfile(fullfile(ravenDir,'src','external','GLPKmex',['glpkcc.' mexext]))
            downloadRavenBinaries('glpk','errorOnFailure',true);
        end
        cd(fullfile(ravenDir,'src','external','GLPKmex'))
        [xopt, fmin, errnum, extra] = glpk(prob.c, prob.A, prob.b, prob.lb, prob.ub, prob.csense, prob.vartype, prob.osense, solverparams);
        cd(currDir)

        switch errnum % 1 = undefined; 2 = feasible; 3 = infeasible; 4 = no feasible solution; 5 = optimal; 6 = no unbounded solution
            case 5
                res.stat = 1; % Optimal
            case 2
                res.stat = 2; % Feasible, but not optimal
            otherwise
                res.stat = 0;
        end
        res.origStat = errnum;
        res.full     = xopt;
        res.obj      = fmin;
        res.dual     = -extra.lambda*prob.osense;
        res.rcost    = -extra.redcosts*prob.osense;
        if milp
            % glpk reports no gap; a proven optimum has none, anything else
            % is not accepted by callers that test the gap
            if res.stat == 1
                res.mipgap = 0;
            else
                res.mipgap = inf;
            end
        end
        %% Use scip
    case {'soplex','scip'} % Old 'soplex' option also allowed
        % scip takes a row range [rl,ru] rather than a right-hand side plus
        % a sense, so csense has to be translated into that range. Passing
        % [-b,b] is only the same problem when every row is an equality with
        % b = 0, which is the case for solveLP but for none of the MILPs
        % built elsewhere in RAVEN.
        rl = full(prob.b(:));
        ru = rl;
        csense = prob.csense(:);
        rl(csense=='L') = -inf;   % A*x <= b
        ru(csense=='G') = inf;    % A*x >= b
        % The SCIP defaults are a feasibility tolerance of 1e-6 and a dual
        % feasibility tolerance of 1e-7. The tolerances of RAVEN are passed on:
        % with the feasibility tolerance of 1e-9, SCIP stops on the pFBA problem
        % of ecYeastGEM with an error of its LP solver
        scipOpts = struct('tolrfun',defaultparams.feasTol, ...
            'solverOpts',{{'numerics/dualfeastol',defaultparams.optTol}});
        [xopt,fval,exitflag,scipStats] = scip([], prob.c, prob.A, rl, ru, prob.lb, prob.ub, prob.vartype, [], [], [], [], scipOpts);

        %   [x,fval,exitflag,stats] = scip(H, f, A, rl, ru, lb, ub, xtype, sos, qc, nl, x0, opts)
        %
        %   Input arguments*:
        %       H - quadratic objective matrix (sparse, optional [NOT TRIL / TRIU])
        %       f - linear objective vector
        %       A - linear constraint matrix (sparse)
        %       rl - linear constraint lhs
        %       ru - linear constraint rhs
        %       lb - decision variable lower bounds
        %       ub - decision variable upper bounds
        %       xtype - string of variable integrality ("c" continuous, "i" integer, "b" binary)
        %       sos - SOS structure with fields type, index and weight (see below)
        %       qc - Quadratic Constraints structure with fields Q, l, qrl and qru (see below)
        %       nl - Nonlinear Objective and Constraints structure (see below)
        %       x0 - primal solution
        %       opts - solver options (see below)
        %
        %   Return arguments:
        %       x - solution vector
        %       fval - objective value at the solution
        %       exitflag - exit status (see below)
        %       stats - statistics structure
        %
        %   Option Fields (all optional, see also optiset for a list):
        %       solverOpts - specific SCIP options (list of pairs of parameter names and values)
        %       maxiter - maximum LP solver iterations
        %       maxnodes - maximum nodes to explore
        %       maxtime - maximum execution time [s]
        %       tolrfun - primal feasibility tolerance
        %       display - solver display level [0-5]
        %       probfile - write problem to given file
        %       presolvedfile - write presolved problem to file
        %
        %   Return Status, as returned by the MatlabSCIPInterface build that
        %   RAVEN provides and that setRavenSolver points at
        %   (github.com/scipopt/MatlabSCIPInterface). Verified against that
        %   binary with a bounded, an infeasible and an unbounded problem:
        %       1 - Problem Solved to Optimality
        %       2 - Problem is Infeasible
        %       3 - Problem is Unbounded
        %
        %   The OPTI Toolbox build of scip uses a different, longer set in
        %   which optimality is 11, infeasibility 12 and unboundedness 13,
        %   with the lower numbers meaning "a limit was reached". Those codes
        %   are accepted below as well, so either build reports optimality
        %   correctly; only OPTI's 1 ("User Interrupted") is ambiguous, and
        %   reading it as optimal is no worse than the previous mapping,
        %   which recognised no status from the shipped build at all.
        
        res.origStat = exitflag;
        res.full = xopt;
        res.obj  = fval;

        switch exitflag
            case {1, 11}                  % solved to optimality
                res.stat = 1;
            case {3, 13}                  % unbounded
                res.stat = 2;
            case {5, 6, 7, 8, 9, 10}      % OPTI: a limit was reached, so a
                res.stat = 2;             % solution may exist but is not proven optimal
            otherwise                     % 2/12 infeasible, 0 unknown, 4, 14
                res.stat = 0;
        end

        if milp
            % Callers such as ftINIT compare this against their own
            % params.MIPGap, so it has to be the quantity the gurobi branch
            % reports there: a relative gap. It is derived from the bounds
            % rather than read from scipStats.BBgap, whose units are not
            % documented. inf where no gap can be established, so that a
            % caller testing "gap small enough" does not accept the solution.
            if res.stat == 1
                res.mipgap = 0;
            else
                res.mipgap = inf;
                primal = scipStats.PrimalBound;
                if isfinite(primal) && abs(primal) > 1e-10
                    res.mipgap = abs(primal-scipStats.DualBound)/abs(primal);
                end
            end
        end
    %% Use HiGHS through the MEX interface callhighs
    case 'highs'
        % callhighs takes a row range [rl,ru] like scip, and strings for the
        % variable types
        rl = full(prob.b(:));
        ru = rl;
        csense = prob.csense(:);
        rl(csense=='L') = -inf;   % A*x <= b
        ru(csense=='G') = inf;    % A*x >= b
        lb = prob.lb(:);
        ub = prob.ub(:);
        vartype = lower(prob.vartype(:));
        isBin = vartype=='b';
        lb(isBin) = max(lb(isBin),0);   % binary variables are integers within [0,1]
        ub(isBin) = min(ub(isBin),1);
        if milp
            integrality = repmat("c",numel(vartype),1);
            integrality(vartype~='c') = "i";
        else
            integrality = [];
        end
        solverparams.output_flag                  = false;
        solverparams.primal_feasibility_tolerance = defaultparams.feasTol;
        solverparams.dual_feasibility_tolerance   = defaultparams.optTol;
        if milp
            solverparams.mip_feasibility_tolerance = 1e-9; % HiGHS accepts no tolerance below 1e-10
            solverparams.mip_rel_gap               = defaultparams.relMipGapTol;
            solverparams.mip_abs_gap               = defaultparams.absMipGapTol;
            solverparams.time_limit                = defaultparams.timeLimit; % seconds
            if verbose
                solverparams.output_flag = true;
            end
        end
        solverparams = structUpdate(solverparams,highsParams(params));
        osense = 1;
        if isfield(prob,'osense')
            osense = prob.osense;
        end
        if osense < 0
            objSense = "max";
        else
            objSense = "min";
        end
        [sol,info] = callhighs(prob.c, sparse(prob.A), rl, ru, lb, ub, [], integrality, solverparams, objSense);

        res.origStat = char(info.model_status_string);
        hasSol = isfield(sol,'value_valid') && sol.value_valid && info.primal_solution_status == 2;
        switch res.origStat
            case 'Optimal'
                res.stat = 1;
            case {'Time limit reached','Iteration limit reached','Solution limit reached','Interrupted by user'}
                % a solution that is feasible but not proven optimal
                res.stat = 2*double(hasSol);
            case 'Unbounded'
                res.stat = 2;
            otherwise
                res.stat = 0;
        end
        if hasSol
            res.full = sol.col_value;
            res.obj  = info.objective_function_value;
        end
        if ~milp && isfield(sol,'dual_valid') && sol.dual_valid
            res.dual  = -sol.row_dual*osense;
            res.rcost = -sol.col_dual*osense;
        end
        if milp
            if res.stat == 1
                res.mipgap = 0;
            else
                res.mipgap = inf;
                if isfinite(info.mip_gap)
                    res.mipgap = info.mip_gap;
                end
            end
        end
    otherwise
        error('RAVEN solver not defined or unknown. Try using setRavenSolver(''solver'').');
end
%Flag a solve that ended on the time limit. res.stat cannot express this on
%its own: a solver that times out with an incumbent solution in hand reports
%the same status as one that finished, and a solver that times out with
%nothing reports the same status as an infeasible problem. The raw status in
%res.origStat does distinguish the two, but only in solver-specific terms,
%so it is translated here where the solver is still known.
res.hitTimeLimit=hitTimeLimit(solver,res,milp);
if res.stat>0
    res.full=res.full(1:size(prob.a,2));
end
%Strip the auxiliary rows/columns that were added for conditioning, so that
%the result matches the dimensions of the original problem. res.full is
%already truncated to the original variables above (prob.a is left untouched).
if condApplied
    if isfield(res,'dual') && numel(res.dual)>condInfo.nOrigRows
        res.dual=res.dual(1:condInfo.nOrigRows);
    end
    if isfield(res,'rcost') && numel(res.rcost)>condInfo.nOrigCols
        res.rcost=res.rcost(1:condInfo.nOrigCols);
    end
end
end

function s_merged=structUpdate(s_old,s_new)
%Remove overlapping fields from first struct;
%Obtain all unique names of remaining fields;
%Merge both structs
s_merged = rmfield(s_old, intersect(fieldnames(s_old), fieldnames(s_new)));
names = [fieldnames(s_merged); fieldnames(s_new)];
s_merged = cell2struct([struct2cell(s_merged); struct2cell(s_new)], names, 1);
end

function params = highsParams(params)
%Translate the option names that RAVEN functions pass to every solver (those
%of Gurobi) into the HiGHS names. Names that HiGHS has itself are kept; the
%other names are left out, as the other solvers ignore options that they do
%not have.
map = {'TimeLimit','time_limit'; 'MIPGap','mip_rel_gap'; ...
    'Threads','threads'; 'OutputFlag','output_flag'; 'IntFeasTol','mip_feasibility_tolerance'; ...
    'intTol','mip_feasibility_tolerance'; 'FeasibilityTol','primal_feasibility_tolerance'; ...
    'OptimalityTol','dual_feasibility_tolerance'};
for i = 1:size(map,1)
    if isfield(params,map{i,1})
        value = params.(map{i,1});
        params = rmfield(params,map{i,1});
        switch map{i,2}
            case {'random_seed','threads'}
                value = int32(value);
            case 'mip_feasibility_tolerance'
                value = max(value,1e-10); % the smallest tolerance that HiGHS accepts
            case 'output_flag'
                value = logical(value);
        end
        params.(map{i,2}) = value;
    end
end
known = fieldnames(callhighs("defopts"));
names = fieldnames(params);
params = rmfield(params,names(~ismember(names,known)));
end

function timeLimit = hitTimeLimit(solver,res,milp)
%Report whether the solver that produced res stopped on its time limit. Each
%solver has its own status codes for this, and the "cobra" option hands the
%status of the solver that COBRA dispatched to straight through, so that
%solver is looked up as well.
global CBT_LP_SOLVER CBT_MILP_SOLVER
timeLimit=false;
if ~isfield(res,'origStat')
    return;
end
if strcmp(solver,'cobra')
    if milp
        solver=CBT_MILP_SOLVER;
    else
        solver=CBT_LP_SOLVER;
    end
    if isempty(solver) || ~ischar(solver)
        return;
    end
end
origStat=res.origStat;
isText=ischar(origStat) || isstring(origStat);
isCode=isnumeric(origStat) && isscalar(origStat);
switch lower(solver)
    case 'gurobi'
        timeLimit=isText && strcmp(origStat,'TIME_LIMIT');
    case 'mosek'
        timeLimit=isText && strcmp(origStat,'MSK_RES_TRM_MAX_TIME');
    case 'glpk'
        %109 from the simplex method, 209 from the interior point method
        timeLimit=isCode && ismember(origStat,[109 209]);
    case {'scip','soplex'}
        timeLimit=isCode && origStat==5;
    case 'highs'
        timeLimit=isText && strcmp(origStat,'Time limit reached');
    case {'ibm_cplex','tomlab_cplex','cplex_direct'}
        %11 for an LP, 107 and 108 for a MILP with and without an integer
        %solution found before the limit was reached
        timeLimit=isCode && ismember(origStat,[11 107 108]);
end
end

function paramlist = renameparams(paramlist,old,new)
if ~iscell(paramlist)
    wasNoCell = true;
    paramlist={paramlist};
else
    wasNoCell = false;
end
for i=1:numel(old)
    paramlist = regexprep(paramlist,old{i},new{i});
end
if wasNoCell
    paramlist=paramlist{1};
end
end

function found = solverInterfaceFound(solver)
% true if the MATLAB interface of the solver can be found. It does not test a
% licence or a solve, and an unknown name is accepted so that the solver switch
% below reports it.
switch solver
    case 'gurobi'
        found = ~isempty(which('gurobi'));
    case 'highs'
        found = ~isempty(which('callhighs'));
    case 'glpk'
        found = ~isempty(which('glpkcc'));
    case 'scip'
        found = ~isempty(which('scip'));
    otherwise
        found = true;
end
end
