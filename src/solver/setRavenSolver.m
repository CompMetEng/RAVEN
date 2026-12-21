function setRavenSolver(solver, varargin)
% setRavenSolver  Set the solver for RAVEN.
%
% Sets the solver for RAVEN and stores the choice in the MATLAB preferences
% (group RAVEN, name solver), so it is used in later MATLAB sessions and by
% every RAVEN folder of this MATLAB installation. With persist set to false
% the choice holds for the current MATLAB session only and the stored
% preference is left unchanged.
%
% Parameters
% ----------
% solver : char
%     string with solver name. The following options are available:
%
%     - glpk : uses the RAVEN-provided MEX interface, which is downloaded
%       with downloadRavenBinaries when it is not present. Solves LPs and MILPs; for
%       MILPs the RAVEN:glpkMILP warning states that Gurobi is much faster
%       and more reliable for larger problems.
%     - gurobi : requires a working Gurobi installation.
%     - scip : uses the SCIP MEX interface on the MATLAB path. When none
%       is found, the RAVEN-provided interface for Linux, macOS (Apple
%       silicon and Intel) and Windows is downloaded with
%       downloadRavenBinaries.
%     - highs : uses the HiGHS MEX interface (callhighs) on the MATLAB path.
%       When none is found, the RAVEN-provided interface for the same
%       platforms is downloaded with downloadRavenBinaries.
%     - cobra : requires a working COBRA Toolbox installation. RAVEN
%       parses the problem to COBRA and uses the solver that is set by
%       changeCobraSolver. For MILPs, the RAVEN:glpkMILP warning is issued
%       when COBRA's MILP solver is GLPK.
%
% Name-Value Arguments
% --------------------
% persist : logical
%     store the choice as a MATLAB preference (default true)
%
% Examples
% --------
%     setRavenSolver('highs');
%     setRavenSolver('gurobi', 'persist', false);   % this session only
solver=char(solver);
persist = true;
if ~isempty(varargin)
    if numel(varargin) == 2 && strcmpi(varargin{1}, 'persist')
        persist = logical(varargin{2});
    else
        error('RAVEN:setRavenSolver:input', 'The only name-value argument is ''persist''.');
    end
end
switch solver
    case 'cobra'
        global CBT_LP_SOLVER;
        if isempty(CBT_LP_SOLVER)
            error('COBRA toolbox is not initialized, run ''initCobraToolbox()''')
        else
            storeSolver('cobra', persist);
        end
    case 'mosek'
        error('MOSEK support has been discontinued since RAVEN 2.3.0.')
    case 'gurobi'
        storeSolver(solver, persist)
    case 'glpk'
        if isempty(which('glpkcc'))
            try
                downloadRavenBinaries('glpk','errorOnFailure',true);
            catch ME
                error('The GLPK MEX interface was not found and could not be downloaded (%s).',ME.message)
            end
            addpath(fullfile(findRAVENroot(),'src','external','GLPKmex'));
        end
        storeSolver(solver, persist)
    case 'soplex'
        error('The ''soplex'' solver is replaced by ''scip''.')
    case 'highs'
        if isempty(which('highsmex'))
            try
                downloadRavenBinaries('highs','errorOnFailure',true);
            catch ME
                error('The HiGHS MEX interface was not found and could not be downloaded (%s). Instructions on how to compile it are found at https://github.com/savyasachi/HiGHSMEX',ME.message)
            end
            addpath(fullfile(findRAVENroot(),'src','external','highs'));
        end
        try
            version = callhighs("ver"); %#ok<NASGU> The MEX file might fail on this system
            storeSolver('highs', persist)
        catch
            error('Unable to use the HiGHS MEX interface. Instructions on how to compile it are found at https://github.com/savyasachi/HiGHSMEX')
        end
    case 'scip'
        if isempty(which('scip'))
            % The user might have installed SCIP manually; otherwise the
            % RAVEN-provided MEX interface is downloaded
            try
                downloadRavenBinaries('scip','errorOnFailure',true);
            catch ME
                error('SCIP not found and the RAVEN-provided SCIP MEX interface could not be downloaded (%s). Instructions on how to compile the SCIP MEX file are found at https://github.com/scipopt/MatlabSCIPInterface',ME.message)
            end
            addpath(fullfile(findRAVENroot(),'src','external','scip'));
        end
        try
            scip; % The MEX file might fail on this system
            storeSolver('scip', persist)
        catch
            error('Unable to use the SCIP MEX interface. Instructions on how to compile the SCIP MEX file are found at https://github.com/scipopt/MatlabSCIPInterface')
        end
    otherwise
        error('Invalid solver defined')
end
global RAVENSOLVER
RAVENSOLVER = solver;
end

function storeSolver(solver, persist)
% Store the solver as a MATLAB preference unless the choice is for this session only.
if persist
    setpref('RAVEN','solver',solver)
end
end
