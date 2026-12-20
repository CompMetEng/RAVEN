function setRavenSolver(solver)
% setRavenSolver  Set the solver for RAVEN.
%
% Sets the solver for RAVEN and optionally saves a default value to MATLAB
% startup.
%
% Parameters
% ----------
% solver : char
%     string with solver name. The following options are available:
%
%     - glpk : uses RAVEN-provided binaries. Solves LPs and MILPs; for
%       MILPs the RAVEN:glpkMILP warning states that Gurobi is much faster
%       and more reliable for larger problems.
%     - gurobi : requires a working Gurobi installation.
%     - scip : uses the SCIP MEX interface on the MATLAB path. When none
%       is found, the RAVEN-provided interface for Linux, macOS (Apple
%       silicon and Intel) and Windows is downloaded with
%       downloadRavenSolver.
%     - cobra : requires a working COBRA Toolbox installation. RAVEN
%       parses the problem to COBRA and uses the solver that is set by
%       changeCobraSolver. For MILPs, the RAVEN:glpkMILP warning is issued
%       when COBRA's MILP solver is GLPK.
%
% Examples
% --------
%     setRavenSolver(solver);
solver=char(solver);
switch solver
    case 'cobra'
        global CBT_LP_SOLVER;
        if isempty(CBT_LP_SOLVER)
            error('COBRA toolbox is not initialized, run ''initCobraToolbox()''')
        else
            setpref('RAVEN','solver','cobra');
        end
    case 'mosek'
        error('MOSEK support has been discontinued since RAVEN 2.3.0.')
    case {'glpk','gurobi'}
        setpref('RAVEN','solver',solver)
    case 'soplex'
        error('The ''soplex'' solver is replaced by ''scip''.')
    case 'scip'
        if isempty(which('scip'))
            % The user might have installed SCIP manually; otherwise the
            % RAVEN-provided MEX interface is downloaded
            try
                downloadRavenSolver('scip');
            catch ME
                error('SCIP not found and the RAVEN-provided SCIP MEX interface could not be downloaded (%s). Instructions on how to compile the SCIP MEX file are found at https://github.com/scipopt/MatlabSCIPInterface',ME.message)
            end
            addpath(fullfile(findRAVENroot(),'src','external','scip'));
        end
        try
            scip; % The MEX file might fail on this system
            setpref('RAVEN','solver','scip')
        catch
            error('Unable to use the SCIP MEX interface. Instructions on how to compile the SCIP MEX file are found at https://github.com/scipopt/MatlabSCIPInterface')
        end
    otherwise
        error('Invalid solver defined')
end
global RAVENSOLVER
RAVENSOLVER = solver;
end
