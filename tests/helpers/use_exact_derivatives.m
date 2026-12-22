function use_exact_derivatives(nmpc, p)
% Gives rtimpc CasADi's derivatives of the final cost and constraints, instead of finite differences
% Needs CasADi on the path (casadi.org)
    x = casadi.SX.sym('x', numel(p.x0));
    cost = p.end_cost(x);
    [H, g] = hessian(cost, x);
    cost_and_derivatives = casadi.Function('V', {x}, {cost, g, H});
    nmpc.Weights.TerminalCostFcn = @(x, u, ref) numeric_outputs(cost_and_derivatives, x);
    if isempty(p.end_constr), return, end

    constr = p.end_constr(x);
    w = casadi.SX.sym('w', numel(constr));
    J = casadi.Function('J', {x}, {jacobian(constr, x)});
    H = casadi.Function('H', {x, w}, {hessian(w'*constr, x)});
    nmpc.Jacobian.TerminalConstraintFcn = @(x) full(J(x));
    nmpc.Hessian.TerminalConstraintFcn = @(x, w) full(H(x, w));
end

function [V, g, H] = numeric_outputs(f, x)
    [V, g, H] = f(x);
    V = full(V);  g = full(g);  H = full(H);
end
