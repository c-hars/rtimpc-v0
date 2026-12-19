function [cost, X, U] = solve_ipopt(p)
% Needs CasADi on the path (casadi.org)
    p = set_problem_defaults(p);
    nx = numel(p.x0);  nu = numel(p.u_min);
    opti = casadi.Opti();
    X = opti.variable(nx, p.N + 1);
    U = opti.variable(nu, p.N);
    Y = p.C * X;
    opti.subject_to(X(:, 1) == p.x0)
    J = 0;
    for i = 1:p.N
        if i > 1, J = J + (Y(:, i) - p.y_ref)' * p.Qy * (Y(:, i) - p.y_ref); end
        J = J + (U(:, i) - p.u_ref)' * p.R * (U(:, i) - p.u_ref) + p.r' * U(:, i);
        opti.subject_to(X(:, i+1) == rk4(p.dynamics, X(:, i), U(:, i), p.Ts))
        opti.subject_to(U(:, i) >= p.u_min)
        opti.subject_to(U(:, i) <= p.u_max)
        for j = find(isfinite(p.x_min))', opti.subject_to(X(j, i+1) >= p.x_min(j)), end
    end
    J = J + (Y(:, end) - p.y_ref)' * p.Qyf * (Y(:, end) - p.y_ref);
    if ~isempty(p.x_end), opti.subject_to(X(:, end) == p.x_end), end
    opti.minimize(J)
    opti.set_initial(X, p.x_guess)
    opti.set_initial(U, repmat(p.u_ref, 1, p.N))
    opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'tol', 1e-10))
    solution = opti.solve();
    cost = solution.value(J);
    X = solution.value(X);
    U = reshape(solution.value(U), nu, p.N);
end

function x = rk4(f, x, u, h)
    k1 = f(x, u);
    k2 = f(x + h/2 * k1, u);
    k3 = f(x + h/2 * k2, u);
    k4 = f(x + h * k3, u);
    x = x + h/6 * (k1 + 2*k2 + 2*k3 + k4);
end
