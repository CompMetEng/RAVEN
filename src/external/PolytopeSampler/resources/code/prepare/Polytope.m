% Modified for RAVEN on 17 December 2026; the changes are listed in src/external/PolytopeSampler/README.md.
classdef Polytope < handle
   % The problem is defined by exp(-f(z)) over {z = Tx+y where Ax = b, lb <= x <= ub}
   properties
      A       % constraint matrix A
      b       % constraint vector b
      T       % transformation T of the domain
      y       % shift of the domain
      barrier % TwoSidedBarrier
      f       % the objective function and its derivatives in the original space
      w      % Lewis weight
      df
      ddf
      original
      opts
      vdim	% oracles assumes each vector is along "dim"-th dimension
      checkConsistency = true % check that the equality constraints of the problem are consistent (only before the rows from the interior-point steps are added)
      clipped % indices of the original variables with a bound beyond +-1e7
   end
   
   % derived variables
   properties
      center      % analytic center
      n
      width       % estimate of width of each variable
      
      fZero       % whether f is completely zero
      fHandle     % whether f is handle or not
      dfHandle    % whether df is handle or not
      ddfHandle   % whether ddf is handle or not
      
      % Assumed each row of T contains at most 1 non-zero
      Tidx        % T x = x(Tidx) .* Ta
      Ta          % T x = x(Tidx) .* Ta
      Tdf         % T' * df
      Tddf        % (T.^2)' * ddf
   end
   
   methods
      function o = Polytope(P, opts)
         % Input: a structure P with the following fields
         %  .Aineq
         %  .bineq
         %  .Aeq
         %  .beq
         %  .lb
         %  .ub
         %  .f
         %  .df
         %  .ddf
         % describing a log-concave distribution given by
         %   exp(-sum f_i(x_i))
         %       over
         %   {Aineq x <= bineq, Aeq x = beq, lb <= x <= ub}
         % where f is given by a vector function of its first and second
         % derivatives.
         %
         % Case 1: df is not defined
         %   f(x) = 0.
         % In this case, f, ddf must be empty.
         %
         % Case 2: df is a vector
         %   f_i(x_i) = df_i x_i.
         % In this case, f, ddf must be empty.
         %
         % Case 3: df is a function handle
         %   f need to be defined as a function handle.
         %   df need to be the derivative of f
         %   ddf is optional. Providing ddf improves the mixing time.
         if isa(P, 'Polytope')
            o = P;
            return;
         end
         P = standardize_problem(P);
         o.original = P;
         
         %% Convert the polytope into {Ax=b, lb<=x<=ub} form
         nP = size(P.Aeq, 2);
         nIneq = size(P.Aineq, 1);
         nEq = size(P.Aeq, 1);
         
         o.A = [P.Aeq sparse(nEq, nIneq); P.Aineq speye(nIneq)];
         o.b = [P.beq; P.bineq];
         o.f = P.f;
         o.df = P.df;
         o.ddf = P.ddf;
         lb = [P.lb; zeros(nIneq, 1)];
         ub = [P.ub; Inf*ones(nIneq, 1)];
         o.center = [];
         o.opts = opts.presolve;
         
         o.fHandle = isa(o.f, 'function_handle');
         o.dfHandle = isa(o.df, 'function_handle');
         o.ddfHandle = isa(o.ddf, 'function_handle');
         o.vdim = 1;
         
         if (~o.fHandle && ~o.dfHandle && ~o.ddfHandle)
            normf = norm(o.f) + norm(o.df) + norm(o.ddf);
            o.fZero = (normf == 0);
         else
            o.fZero = false;
         end
         
         %% Move all variables with lb == ub to Ax = b
         fixedVars = abs(ub - lb) < eps * (1 + abs(ub) + abs(lb)); % equal up to eps; < also handles Inf
         if sum(fixedVars) ~= 0
            I = speye(length(lb));
            o.A = [I(fixedVars, :); o.A];
            o.b = [(lb(fixedVars)+ub(fixedVars))/2; o.b];
            ub(fixedVars) = +Inf;
            lb(fixedVars) = -Inf;
         end
         o.clipped = find(lb(1:nP) < -1e7 | ub(1:nP) > 1e7); % original variables whose bound is replaced by +-1e7
         o.barrier = TwoSidedBarrier(max(lb,-1e7), min(ub,1e7));
         o.barrier.extraHessian = opts.extraHessian;
         
         %% Update the transformation Tx + y
         o.T = sparse(nP, length(lb));
         o.T(:,1:nP) = speye(nP);
         o.updateT();
         o.y = zeros(nP, 1);
         
         %% Simplify the polytope
         if o.opts.runSimplify
            if (~o.fZero)
               o.fZero = true;
               o.simplify();
               o.fZero = false;
            end
            o.simplify();
            
            if isempty(o.center)
               o.opts.logFunc('Polytope:simplify', ['Run interior point methods to find the analytic center:' newline]);
               o.center = analytic_center(o.A, o.b, o, o.opts, o.center);
            end
            o.shift_barrier(o.center);
            o.reorder();
         else
            o.reorder();
         end
         
         o.b = o.b(:); % an empty b can become 1 x 0
         
         %% Give Warning for Unbounded Polytope
         o.width = o.estimate_width(o.center);
         if (max(o.width) > 1e9)
            warning('Polytope:Unbounded', 'Domain seems to be unbounded. Either add a Gaussian term via f, df, ddf or add bounds to variable via lb and ub.');
         end
         % bounds beyond 1e7 are clipped to 1e7, so the width stays below 1e9 for an unbounded domain
         if o.n > 0 && ~isempty(o.clipped)
            widthClipped = abs(o.Ta(o.clipped)) .* o.width(o.Tidx(o.clipped));
            if any(widthClipped > 1e6)
               warning('Polytope:Unbounded', 'Domain seems to be unbounded in %i variable(s): their bounds beyond 1e7 are clipped to 1e7 and the samples depend on this clipping. Either add a Gaussian term via f, df, ddf or add bounds to variable via lb and ub.', sum(widthClipped > 1e6));
            end
         end
         
         %% Use the user-given center if it is given
         if ~isempty(P.center)
            % map the center to the reduced space, set the coordinates not in the
            % original space (slacks, split columns) from Ax = b and compute the weight
            x = o.center;
            if isempty(x), x = o.barrier.center; end
            mapped = (o.Ta ~= 0);
            M = o.Tidx(mapped);
            x(M) = (P.center(mapped) - o.y(mapped)) ./ o.Ta(mapped);
            U = setdiff((1:o.n)', M);
            if ~isempty(o.A)
               % the coordinates of the user are kept; only the others are moved to satisfy Ax = b
               r = o.b - o.A*x;
               if ~isempty(U)
                  AU = o.A(:, U);
                  solver = MexSolver(AU, 0.0, 0, 1);
                  solver.setScale(ones(numel(U), 1));
                  x(U) = x(U) + AU' * solver.solve(r);
               end
               if any(abs(o.A*x - o.b) > 1e-8 * (1 + abs(o.b) + abs(o.A)*abs(x)))
                  error('Polytope:Infeasible', 'The given center does not satisfy the equality constraints.');
               end
            end
            if any(x >= o.barrier.ub | x <= o.barrier.lb)
               error('Polytope:Infeasible', 'The given center is not an interior point of the domain.');
            end
            % the Lewis weights belong to the polytope; the centre found here is not used
            [~, ~, ~, o.w] = lewis_center(o.A, o.b, o, o.opts, x);
            o.center = x;
         else
            %% Recenter again and make sure it is feasible
            [o.center, ~, ~, o.w] = lewis_center(o.A, o.b, o, o.opts, o.center);
            [~, hess] = o.lewis_center_oracle(o.center, o.w);
            if ~isempty(o.A)
               solver = MexSolver(o.A, 0.0, 0, 1);
               solver.setScale(1./hess);
               o.center = o.center + (o.A' * solver.solve(o.b - o.A*o.center))./hess;
            end
            
            if (any(o.center > o.barrier.ub) || any(o.center < o.barrier.lb))
               error('Polytope:Infeasible', 'The algorithm cannot find a feasible point.');
            end
            o.refine_center();
         end
      end
      
      function refine_center(o)
         % The centre has to satisfy A x = b. For a polytope that is extremely thin in
         % some directions the linear solve is not accurate and the centre misses the
         % equality constraints by a large amount. A few refinement steps repair a
         % small miss; if the miss stays large, the solver cannot sample this domain
         % and the sampler stops here instead of returning draws off the domain.
         if isempty(o.A)
            return
         end
         [~, hess] = o.lewis_center_oracle(o.center, o.w);
         x = o.center;
         rel = Inf;
         for iter = 0:5
            r = o.b - o.A*x;
            rel = max(abs(r) ./ (1 + abs(o.b) + abs(o.A)*abs(x)));
            if rel <= 1e-10 || iter == 5
               break
            end
            solver = MexSolver(o.A, 0.0, 0, 1);
            solver.setScale(1./hess);
            xNew = x + (o.A' * solver.solve(r))./hess;
            if any(xNew >= o.barrier.ub | xNew <= o.barrier.lb)
               break
            end
            x = xNew;
         end
         if rel > 1e-3
            error('Polytope:Numerical', ['The domain is so thin in some directions that the solver cannot keep the ' ...
               'equality constraints (the centre misses them by %.1e relative to the size of the terms). ' ...
               'The ratio of the largest to the smallest width of the variables is %.1e.'], rel, max(o.width)/max(min(o.width), eps));
         end
         o.center = x;
      end

      function w = estimate_width(o, x)
         % Compute the width of the Dikin ellipse of the polytope:
         % w_i = sqrt(ei' H^{-1/2} (I - P) H^(-1/2} ei)
         
         solver = MexSolver(o.A, 0.0, 0, 1);
         if nargin == 1 || isempty(x)
            hess = ones(size(o.A,2), 1);
         else
            [~, hess] = o.analytic_center_oracle(x);
         end
         solver.setScale(1./hess);
         tau = solver.leverageScoreComplement();
         w = sqrt((max(tau,0))./hess)+eps;
      end
      
      function simplify(o)
         o.opts.logFunc('Polytope:simplify', sprintf('Start simplifying the problem.\nInitially, there are %i variables and %i constraints.\n', o.n, size(o.A,1)));
         o.rescale();
         o.split_dense_cols(o.opts.splitDenseCols);
         o.reorder();
         changed = true;
         while changed
            while changed
               changed = false;
               changed = changed | o.remove_dependent_rows();
               changed = changed | o.remove_fixed_variables(); %remove_fixed_variables can only be called after remove_dependent_rows
               o.reorder();
            end
            o.checkConsistency = false; % the rows that follow come from approximate centres
            changed = o.extract_collapsed_variables();
         end
         o.opts.logFunc('Polytope:simplify', sprintf('Finish simplifying the problem.\nNow, there are %i variables and %i constraints.\n', o.n, size(o.A,1)));
      end
      
      function [g, h] = analytic_center_oracle(o, x)
         [~, g, h] = o.f_oracle(x);
         g = g + o.barrier.gradient(x);
         h = h + o.barrier.hessian(x);
      end
      
      function [g, h] = lewis_center_oracle(o, x, w)
         [~, g, h] = o.f_oracle(x);
         g = g + w .* o.barrier.gradient(x);
         h = h + w .* o.barrier.hessian(x);
      end
      
      function [f, g, h] = f_oracle(o, x)
         if (o.fZero)
            f = 0; g = 0; h = 0;
            return;
         end
         
         if o.vdim == 2
            x = x';
         end
         
         if (o.fHandle || o.dfHandle || o.ddfHandle)
            z = o.Ta .* x(o.Tidx,:) + o.y;
         end
         
         k = size(x, 2);
         if o.fHandle
            f = zeros(1, k);
            for i = 1:k
               f(i) = o.f(z(:,i));
            end
         else
            if (~o.dfHandle) % when f is just linear
               f = o.Tdf' * x;
            else
               f = o.f * ones(1,k);
            end
         end
         
         if o.dfHandle
            g = zeros(o.n, k);
            for i = 1:k
               g(o.Tidx, i) = o.Ta .* o.df(z(:,i));
            end
         else % when f is just linear
            g = o.Tdf * ones(1,k);
         end
         
         if o.ddfHandle
            h = zeros(o.n, k);
            for i = 1:k
               h(o.Tidx, i) = (o.Ta.*o.Ta) .* o.ddf(z(:,i));
            end
         else
            h = o.Tddf * ones(1,k);
         end
         
         if o.vdim == 2
            f = f';
            g = g';
            h = h';
         end
      end
      
      function set_vdim(o, vdim)
         o.vdim = vdim;
         o.barrier.set_vdim(vdim);
      end
   end
   
   methods (Access = private)
      function o = append_map(o, S, z)
         % Perform a change of variables
         % from the representation {Tx+y : x in P} to
         % {Tx+y, x = Sw+z : Sw+z in P}
         % (internal use only)
         
         % WARNING: This does not handle the ub and lb changes
         % It only update A, T and y
         if nargin < 3, z = zeros(size(S,1),1); end
         
         o.b = o.b - o.A * z;
         o.A = o.A * S;
         o.y = o.y + o.T * z;
         o.T = o.T * S;
         o.updateT();
      end
      
      function rescale(o, x)
         % Rescale the problem so it is in a better numerical form.
         
         % do not rescale if A has zero or one contraints/variables
         if min(size(o.A)) <= 1, return; end
         
         if nargin == 1 || isempty(x) || isempty(o.width)
            hess = ones(size(o.A,2), 1);
         else
            [~, hess] = o.analytic_center_oracle(x);
            hess = hess + 1./(o.width.*o.width);
         end
         
         [cscale,rscale] = gmscale(o.A./sqrt(hess)', 0, 0.9);
         o.A = diag(sparse(1./rscale)) * o.A;
         o.b = o.b./rscale;
         o.barrier.set_bound(o.barrier.lb .* cscale, o.barrier.ub .* cscale);
         o.append_map(diag(sparse(1./cscale)));
         
         if ~isempty(o.center)
            o.center = o.center .* cscale;
         end
      end
      
      function shift_barrier(o, x)
         o.append_map(speye(numel(x)), x);
         o.barrier.set_bound(o.barrier.lb - x, o.barrier.ub - x);
         
         if ~isempty(o.center)
            o.center = o.center - x;
         end
      end
      
      function changed = remove_fixed_variables(o)
         % Remove fixed variables implied by Ax = b
         tol = o.opts.removeFixedVariablesTol;
         
         % If the width < tol, we consider it as fixed variables
         d = o.estimate_width();
         solver = MexSolver(o.A, 0.0, 0, 1);
         solver.setScale(ones(size(o.A,2),1));
         x = o.A'*solver.solve(o.b);
         x(abs(x) < tol) = 0;
         fixedVars = (d < tol*(1+abs(x)));
         if sum(fixedVars) > 0
            o.opts.logFunc('Polytope:simplify', sprintf('Removed %i fixed coordinates.\n', sum(fixedVars)));
            changed = true;
            % remove all fixed variables
            S = speye(o.n);
            o.append_map(S(:,~fixedVars), x.*fixedVars);
            o.barrier.set_bound(o.barrier.lb(~fixedVars), o.barrier.ub(~fixedVars));
            if ~isempty(o.center)
               o.center = o.center(~fixedVars);
            end
         else
            changed = false;
         end
      end
      
      function reorder(o)
         % Reorder vertices such that cholesky has better sparsity pattern
         
         % compute the cost of chol decomposition
         function s = cholCost(H, P)
            count = symbfact(H(P,P));
            s = sum(count.^2);
         end
         
         m = size(o.A,1);
         H = o.A * o.A' + diag(sparse(ones(m,1)));
         
         p_dissect = dissect(H); p_amd = amd(H);
         
         if (cholCost(H, p_dissect) < cholCost(H, p_amd))
            p = p_dissect;
         else
            p = p_amd;
         end
         
         [~, Q] = etree(H(p,p));
         p = p(Q);
         
         o.A = o.A(p,:); o.b = o.b(p);
      end
      
      function changed = remove_dependent_rows(o)
         % Remove redundant rows in A
         
         % With zero row, diag(L) does not indicate dependent rows
         % correctly. So, we remove zero row first.
         zeroRows = full(sum(o.A~=0, 2))==0;
         if o.checkConsistency && any(abs(o.b(zeroRows)) > 1e-8 * (1 + abs(o.b(zeroRows))))
            error('Polytope:Infeasible', 'The equality constraints are inconsistent (a constraint 0 = b with b ~= 0).');
         end
         o.A = o.A(~zeroRows,:); o.b = o.b(~zeroRows);
         
         solver = MexSolver(o.A, 0.0, 0, 1);
         solver.setScale(ones(size(o.A,2),1))
         dL = solver.diagL();
         I = find((dL > 1e-12) .* (dL < 1e+64));
         
         if size(I,1) == size(o.A,1)
            changed = false;
            return; % This is important for empty matrix
         end
         
         % the removed rows must be implied by the kept rows, otherwise Ax = b has no solution
         J = setdiff((1:size(o.A,1))', I);
         if isempty(I)
            x = zeros(size(o.A,2), 1);
         else
            solver = MexSolver(o.A(I,:), 0.0, 0, 1);
            solver.setScale(ones(size(o.A,2),1));
            x = o.A(I,:)' * solver.solve(o.b(I));
         end
         if o.checkConsistency
            tolJ = 1e-8 * (1 + abs(o.b(J)) + abs(o.A(J,:)) * abs(x));
            if any(abs(o.A(J,:) * x - o.b(J)) > tolJ)
               error('Polytope:Infeasible', 'The equality constraints are inconsistent: %i dependent constraint(s) contradict the others.', numel(J));
            end
         end
         o.opts.logFunc('Polytope:simplify', sprintf('Removed %i redundant constraints.\n', size(o.A,1) - size(I, 1)));
         o.A = o.A(I, :);
         o.b = o.b(I);
         changed = true;
      end
      
      function changed = extract_collapsed_variables(o)
         % Extract collapsed variables and move it to constraints
         o.opts.logFunc('Polytope:simplify', ['Run interior point methods to detect fixed coordinates:' newline]);
         [o.center, Ac, bc] = analytic_center(o.A, o.b, o, o.opts, o.center);
         
         changed = ~isempty(Ac);
         
         % update the A and b
         o.A = [Ac; o.A];
         o.b = [bc; o.b];
      end
      
      function split_dense_cols(o, maxNZ)
         % Rewrite P so that each cols has no more than maxNZ non-zeros
         
         if isempty(o.A) || size(o.A,1) <= maxNZ, return; end
         
         % return the original P if it is too dense
         if (nnz(o.A) > maxNZ * size(o.A,2))
            return;
         end
         
         A_ = o.A;
         nzCounts = full(sum(A_~=0,1));
         lb = o.barrier.lb; ub = o.barrier.ub;
         while max(nzCounts)>maxNZ
            [m_,n_] = size(A_);
            badCols = find(nzCounts > maxNZ);
            numBadCols = length(badCols);
            
            newA = cell(numBadCols, 1);
            for j = 1:numBadCols
               i = badCols(j);
               nzIndices = find(A_(:,i));
               midpoint = nzIndices(floor(length(nzIndices)/2));
               last = nzIndices(end);
               newA{j} = [zeros(midpoint,1);A_(midpoint+1:last,i);zeros(m_-last,1)];
               A_(midpoint+1:last,i) = 0;
            end
            
            A_ = horzcat(A_, newA{:});
            A_ = [A_; sparse(numBadCols, n_) -speye(numBadCols,numBadCols)];
            A_(m_+1:m_+numBadCols,badCols) = speye(numBadCols,numBadCols);
            o.b = [o.b; zeros(numBadCols,1)];
            lb = [lb; lb(badCols)];
            ub = [ub; ub(badCols)];
            
            nzCounts = full(sum(A_~=0,1));
         end
         
         o.T = [o.T sparse(size(o.T,1), length(ub)-size(o.T,2))];
         o.updateT();
         o.A = A_;
         o.n = length(lb);
         o.barrier.set_bound(lb, ub);
      end
      
      function updateT(o)
         % assume each row of T has at most 1 non-zeros
         assert(max(full(sum(o.T~=0,2))) <= 1);
         
         o.n = size(o.T,2);
         o.Tidx = int32(full((o.T~=0) * (1:o.n)'));
         o.Tidx(o.Tidx==0) = 1;
         o.Ta = o.T * ones(o.n,1);
         
         if (~o.dfHandle) % when f is just linear
            if numel(o.df) == 0
               o.Tdf = 0;
            else
               o.Tdf = o.T' * o.df;
            end
         end
         
         if (~o.ddfHandle)
            if numel(o.ddf) == 0
               o.Tddf = 0;
            else
               o.Tddf = (o.T.*o.T)' * o.ddf;
            end
         end
      end
      
      
   end
end

function P = standardize_problem(P)
if nonempty(P, 'A')
    error('Polytope:standardize', 'Use Aeq or Aineq instead of A in the model structure.');
end
    
if nonempty(P, 'Aeq')
    n = size(P.Aeq, 2);
elseif nonempty(P, 'Aineq')
    n = size(P.Aineq, 2);
elseif nonempty(P, 'lb')
    n = length(P.lb);
elseif nonempty(P, 'ub')
    n = length(P.ub);
elseif nonempty(P, 'center')
    n = length(P.center);
else
    error('Polytope:standardize', 'For unconstrained problems, an initial point "center" is required.');
end

%% Set all non-existence fields
if ~nonempty(P, 'Aeq')
    P.Aeq = sparse(zeros(0, n));
end

if ~nonempty(P, 'beq')
    P.beq = zeros(size(P.Aeq, 1), 1);
end

if ~nonempty(P, 'Aineq')
    P.Aineq = sparse(zeros(0, n));
end

if ~nonempty(P, 'bineq')
    P.bineq = zeros(size(P.Aineq, 1), 1);
end

if ~nonempty(P, 'lb')
    P.lb = -Inf * ones(n, 1);
end

if ~nonempty(P,'ub')
    P.ub = Inf * ones(n,1);
end

if ~nonempty(P,'center')
    P.center = [];
end

%% Store f, df, ddf, dddf
randVec = randn(n, 1);
hasf = isfield(P, 'f') && ~isempty(P.f);
hasdf = isfield(P, 'df') && ~isempty(P.df);
hasddf = isfield(P, 'ddf') && ~isempty(P.ddf);

if (hasdf && isfloat(P.df) && norm(P.df) == 0)
    hasdf = false;
end

% Case 1: df is empty
if ~hasdf
    assert(~hasf && ~hasddf);% && ~hasdddf);
    P.f = [];
    P.df = [];
    P.ddf = [];
elseif isfloat(P.df) % Case 2: df is a vector
    assert(all(size(P.df) == [n 1]));
    P.f = [];
    P.df = P.df;
    P.ddf = [];
elseif isa(P.df, 'function_handle') % Case 3: df is handle
    assert(hasf);
    assert(isa(P.f,'function_handle'));
    assert(all(size(P.f(randVec)) == [1 1]));
    assert(all(size(P.df(randVec)) == [n 1]));
    P.f = P.f;
    P.df = P.df;
    if hasddf
        if isa(P.ddf, 'function_handle')
            assert(all(size(P.ddf(randVec)) == [n 1]));
        else
            assert(all(size(P.ddf) == [n 1]));
        end
        P.ddf = P.ddf;
    else
        P.ddf = [];
    end
    
    %% Verify f, df, ddf, dddf
    % TODO
end

%% Check the input dimensions
assert(all(size(P.Aineq) == [length(P.bineq) n]));
assert(all(size(P.Aeq) == [length(P.beq) n]));
assert(all(size(P.lb) == [n 1]));
assert(all(size(P.ub) == [n 1]));
assert(all(P.lb <= P.ub));
end

function b = nonempty(obj, field)
    b = isfield(obj, field) && ~isempty(obj.(field));
end
