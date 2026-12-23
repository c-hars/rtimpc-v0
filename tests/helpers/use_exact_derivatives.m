function use_exact_derivatives(nmpc, p)
% Gives rtimpc CasADi's derivatives of the dynamics, cost and constraints, instead of finite differences
% Needs CasADi on the path (casadi.org)
    x = casadi.SX.sym('x', numel(p.x0));
    u = casadi.SX.sym('u', numel(p.u_min));
    exact_hessian = strcmp(nmpc.Optimisation.HessianApproximation, 'exact');

    if p.is_continuous_time  % all steps in one call, as calling CasADi thousands of times is slow
        options = nmpc.Optimisation;
        if ~strcmp(options.Integrator, 'rk4') || ~isempty(options.IntervalLengths), error('use_exact_derivatives only supports rk4 and equal steps.'), end
        x_next = rk4(p.dynamics, x, u, p.Ts, options.IntegratorSubsteps);
        [J, H] = derivatives(x_next, x, u);
        F = casadi.Function('F', {x, u}, {x_next});
        nmpc.Model.IntervalFcn = @(X, U, d) all_steps(F, J, X, U);
        if exact_hessian, nmpc.Hessian.IntervalFcn = @(X, U, d, W) pages(numeric(H, X, U, W), size(X, 2)); end
    else
        [J, H] = derivatives(p.dynamics(x, u), x, u);
        nmpc.Jacobian.StateFcn = @(x, u) numeric(J, x, u);
        if exact_hessian, nmpc.Hessian.StateFcn = @(x, u, w) numeric(H, x, u, w); end
    end

    if ~isempty(p.stage_cost)
        stage_cost = with_derivatives(p.stage_cost(x, u), {x, u});
        nmpc.Weights.StageCostFcn = @(X, U, ref) all_stage_costs(stage_cost, X, U);
        nmpc.Weights.StageCostVectorised = true;
    end
    if ~isempty(p.end_cost)
        end_cost = with_derivatives(p.end_cost(x), {x});
        nmpc.Weights.TerminalCostFcn = @(x, u, ref) numeric(end_cost, x);
    end

    if ~isempty(p.path_constr)
        [J, H] = derivatives(p.path_constr(x, u), x, u);
        nmpc.Jacobian.PathConstraintFcn = @(x, u) numeric(J, x, u);
        nz = numel(p.x0) + numel(p.u_min);
        if exact_hessian, nmpc.Hessian.PathConstraintFcn = @(X, U, W) reshape(numeric(H, X, U, W), nz, nz, []); end
    end
    if ~isempty(p.end_constr)
        [J, H] = derivatives(p.end_constr(x), x, casadi.SX(0, 1));
        nmpc.Jacobian.TerminalConstraintFcn = @(x) numeric(J, x, []);
        if exact_hessian, nmpc.Hessian.TerminalConstraintFcn = @(x, w) numeric(H, x, [], w); end
    end
end

function [J, H] = derivatives(f, x, u)
% Jacobians of f in x and u, and the Hessian of w'*f in [x; u]
    w = casadi.SX.sym('w', numel(f));
    J = casadi.Function('J', {x, u}, {jacobian(f, x), jacobian(f, u)});
    H = casadi.Function('H', {x, u, w}, {hessian(w'*f, [x; u])});
end

function f = with_derivatives(cost, z)
    [H, g] = hessian(cost, vertcat(z{:}));
    f = casadi.Function('f', z, {cost, g, H});
end

function varargout = numeric(f, varargin)
    [varargout{1:nargout}] = f(varargin{:});
    varargout = cellfun(@full, varargout, 'UniformOutput', false);
end

function [X_next, A, B] = all_steps(F, J, X, U)
    X_next = numeric(F, X, U);
    if nargout == 1, return, end
    [A, B] = numeric(J, X, U);
    A = pages(A, size(X, 2));
    B = pages(B, size(X, 2));
end

function [cost, g, H] = all_stage_costs(f, X, U)
    if nargout == 1, cost = numeric(f, X, U); return, end
    [cost, g, H] = numeric(f, X, U);
    H = pages(H, size(X, 2));
end

function A = pages(A, n)
% [A1, A2, ...] from CasADi to A(:, :, i)
    A = reshape(A, size(A, 1), [], n);
end
