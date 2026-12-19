function [cost, X, U] = solve_ipopt(p)
% Needs CasADi on the path (casadi.org)
    p = set_problem_defaults(p);
    nx = numel(p.x0);  nu = numel(p.u_min);
    options = controller(p).Optimisation;
    opti = casadi.Opti();
    X = opti.variable(nx, p.N + 1);
    U = opti.variable(nu, p.N);
    Y = p.C * X;
    y_ref = p.y_ref .* ones(1, p.N);  % one column per step
    opti.subject_to(X(:, 1) == p.x0)
    J = 0;
    for i = 1:p.N
        if i > 1, J = J + (Y(:, i) - y_ref(:, i-1))' * p.Qy * (Y(:, i) - y_ref(:, i-1)); end
        J = J + (U(:, i) - p.u_ref)' * p.R * (U(:, i) - p.u_ref) + p.r' * U(:, i);
        if p.is_continuous_time, x_next = integrate(opti, p.dynamics, X(:, i), U(:, i), p.Ts, options);
        else, x_next = p.dynamics(X(:, i), U(:, i)); end
        opti.subject_to(X(:, i+1) == x_next)
        opti.subject_to(U(:, i) >= p.u_min)
        opti.subject_to(U(:, i) <= p.u_max)
        slack = zeros(nx, 2);
        if isfinite(p.x_constr_penalty_L1)
            slack = opti.variable(nx, 2);
            opti.subject_to(slack(:) >= 0)
            J = J + p.x_constr_penalty_L1 * sum(slack(:)) + p.x_constr_penalty_L2 * sum(slack(:).^2);
        end
        for j = find(isfinite(p.x_min(:, i)))', opti.subject_to(X(j, i+1) >= p.x_min(j, i) - slack(j, 1)), end
        for j = find(isfinite(p.x_max(:, i)))', opti.subject_to(X(j, i+1) <= p.x_max(j, i) + slack(j, 2)), end
    end
    J = J + (Y(:, end) - y_ref(:, end))' * p.Qyf * (Y(:, end) - y_ref(:, end));
    if ~isempty(p.x_end), opti.subject_to(X(:, end) == p.x_end), end
    opti.minimize(J)
    opti.set_initial(X, p.x_guess)
    opti.set_initial(U, repmat(p.u_ref, 1, p.N))
    opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'tol', 1e-10, 'bound_relax_factor', 0))
    solution = opti.solve();
    cost = solution.value(J);
    X = solution.value(X);
    U = reshape(solution.value(U), nu, p.N);
end

function x = integrate(opti, f, x, u, Ts, options)
    rk4 = strcmp(options.Integrator, 'rk4');
    irk = strcmp(options.Integrator, 'irk') && strcmp(options.IRKScheme, 'gauss-legendre');
    if ~rk4 && ~irk, error('solve_ipopt supports rk4 and Gauss-Legendre irk.'), end
    h = Ts / options.IntegratorSubsteps;
    for i = 1:options.IntegratorSubsteps
        if irk
            [A, b] = gauss_legendre(options.IRKStages);
            K = opti.variable(size(x, 1), numel(b));
            for j = 1:numel(b), opti.subject_to(K(:, j) == f(x + h * K * A(j, :)', u)), end
            x = x + h * K * b';
        else
            k1 = f(x, u);
            k2 = f(x + h/2 * k1, u);
            k3 = f(x + h/2 * k2, u);
            k4 = f(x + h * k3, u);
            x = x + h/6 * (k1 + 2*k2 + 2*k3 + k4);
        end
    end
end

function [A, b] = gauss_legendre(stages)
    i = 1:stages-1;
    d = i ./ sqrt(4*i.^2 - 1);
    c = (1 + eig(diag(d, 1) + diag(d, -1))) / 2;
    j = 1:stages;
    A = (c.^j ./ j) / c.^(j-1);
    b = (1 ./ j) / c.^(j-1);
end
