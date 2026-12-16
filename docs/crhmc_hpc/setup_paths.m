function setup_paths()
% setup_paths  Add RAVEN and Gurobi to the path and select Gurobi as the solver.
ravenPath = getenv('RAVEN_PATH');
if isempty(ravenPath)
    error('Set the environment variable RAVEN_PATH to the RAVEN checkout.');
end
addpath(genpath(fullfile(ravenPath, 'src')));
gurobiPath = getenv('GUROBI_MATLAB');
if ~isempty(gurobiPath)
    addpath(gurobiPath);
end
setRavenSolver('gurobi');
setpref('RAVEN', 'progressBar', 'none');
end
