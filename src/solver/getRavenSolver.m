function solver=getRavenSolver()
% getRavenSolver  The solver that RAVEN uses.
%
% This is the solver that setRavenSolver selected in this session, or else the one that
% it stored in the MATLAB preferences. When none is stored, Gurobi is used if it can
% solve a problem, and otherwise HiGHS, whose MEX interface is downloaded if needed.
% This default holds for the session and is not stored. The MEX interface of a stored
% HiGHS, GLPK or SCIP is also downloaded if it is not on the MATLAB path.
%
% Returns
% -------
% solver : char
%     the name of the solver, as in setRavenSolver.
%
% Examples
% --------
%     solver = getRavenSolver();
%
% See also
% --------
% setRavenSolver, optimizeProb

global RAVENSOLVER;
if isempty(RAVENSOLVER)
    if ispref('RAVEN','solver')
        stored = getpref('RAVEN','solver');
        if ~solverInterfaceFound(stored) && ismember(stored,{'highs','glpk','scip'})
            setRavenSolver(stored,'persist',false);
        elseif ~solverInterfaceFound(stored)
            error('RAVEN:badInput', ['The stored RAVEN solver ''%s'' cannot be used because its interface ' ...
                'is not on the MATLAB path. Run checkRaven to test the solvers, or select another solver ' ...
                'with setRavenSolver.'], stored);
        end
        RAVENSOLVER = stored;
    elseif gurobiWorks()
        setRavenSolver('gurobi','persist',false);
    else
        try
            setRavenSolver('highs','persist',false);
        catch ME
            error('RAVEN:badInput', '%s', ['RAVEN solver not defined and the default solver HiGHS is not available (' ME.message '). Try using setRavenSolver(''solver'').']);
        end
    end
end
solver = RAVENSOLVER;
end

function works = gurobiWorks()
% true if Gurobi is on the path and has a licence, which a small problem shows
works = false;
if ~isempty(which('gurobi'))
    try
        result = gurobi(struct('A',sparse(1),'obj',1,'sense','>','rhs',1),struct('OutputFlag',0));
        works = strcmp(result.status,'OPTIMAL');
    catch
    end
end
end

function found = solverInterfaceFound(solver)
% true if the MATLAB interface of the solver can be found. It does not test a
% licence or a solve, and an unknown name is accepted, which optimizeProb
% reports.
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
