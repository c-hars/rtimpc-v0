function use_exact_derivatives(nmpc, p)
% Gives rtimpc CasADi's derivatives of the dynamics, cost and constraints, instead of finite differences
% Needs CasADi on the path (casadi.org)
    x = casadi.SX.sym('x', numel(p.x0));
    u = casadi.SX.sym('u', numel(p.u_min));
    exact_hessian = strcmp(nmpc.Optimisation.HessianApproximation, 'exact');

    [J, H] = derivatives(p.dynamics(x, u), x, u);
    nmpc.Jacobian.StateFcn = @(x, u) numeric(J, x, u);
    if exact_hessian, nmpc.Hessian.StateFcn = @(x, u, w) numeric(H, x, u, w); end

    if ~isempty(p.stage_cost)
        stage_cost = with_derivatives(p.stage_cost(x, u), {x, u});
        nmpc.Weights.StageCostFcn = @(x, u, ref) numeric(stage_cost, x, u);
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
