function nW = parallelWorkersRAVEN(runParallel)
% parallelWorkersRAVEN  Return the parfor worker count for a given setting.
%
% Returns the value for the maximum-workers argument of parfor:
%
%     nW = parallelWorkersRAVEN(runParallel);
%     parfor (i = 1:N, nW)
%         ...
%     end
%
% With nW == 0, parfor runs as a plain for loop and no pool is created. With
% nW == Inf, the Parallel Computing Toolbox manages the pool size. The pool is
% then created here if none exists, and its workers get the solver of the
% current session. When runParallel is true but the Parallel Computing Toolbox
% is not installed, the function prints a message and returns 0.
%
% Parameters
% ----------
% runParallel : logical
%     true to use parallel workers, false for sequential execution.
%
% Returns
% -------
% nW : double
%     0   sequential execution (parfor behaves as a for loop, no pool is
%         required or created).
%     Inf available pool workers (the Parallel Computing Toolbox manages
%         the pool size and creates a pool when none exists).

if ~runParallel
    nW = 0;
    return
end
if isempty(ver('parallel'))
    disp('Cannot find MATLAB Parallel Computing Toolbox, process is not parallelized.')
    nW = 0;
else
    nW = Inf;
    shareSolver();
end
end

function shareSolver()
%Workers do not see the global variable that holds the solver of the client
global RAVENSOLVER
if ~isempty(RAVENSOLVER) && isempty(getCurrentTask)
    pool = gcp;
    if ~isempty(pool)
        wait(parfevalOnAll(pool,@useSolver,0,RAVENSOLVER));
    end
end
end

function useSolver(solver)
global RAVENSOLVER
RAVENSOLVER = solver;
end
