function [cost, X, U] = solve_ipopt(p)
% Needs CasADi on the path (casadi.org)
    p = set_problem_defaults(p);
    nx = numel(p.x0);  nu = numel(p.u_min);
    options = controller(p).Optimisation;
    d = options.IntervalLengths;  % in steps of Ts
    if isempty(d), d = ones(1, p.N); end
    M = numel(d);
    opti = casadi.Opti();
    X = opti.variable(nx, M + 1);
    U = opti.variable(nu, M);
    Y = p.C * X;
    y_ref = p.y_ref .* ones(1, p.N);  % one column per step
    opti.subject_to(X(:, 1) == p.x0)
    J = 0;
    for i = 1:M
        k = sum(d(1:i));  % steps from now to the end of this interval
        if p.is_continuous_time, x_next = integrate(opti, p.dynamics, X(:, i), U(:, i), d(i) * p.Ts, options);
        else, x_next = p.dynamics(X(:, i), U(:, i)); end
        opti.subject_to(X(:, i+1) == x_next)
        opti.subject_to(U(:, i) >= p.u_min)
        opti.subject_to(U(:, i) <= p.u_max)
        W = d(i) * p.Qy;
        if i == M, W = W - p.Qy + p.Qyf; end
        dy = Y(:, i+1) - y_ref(:, k);
        du = U(:, i) - p.u_ref;
        J = J + dy' * W * dy + d(i) * (du' * p.R * du + p.r' * U(:, i));
        J = J + d(i) * limit(opti, X(:, i+1), p.x_min(:, k), p.x_max(:, k), p.x_constr_penalty_L1, p.x_constr_penalty_L2);
        if i < M && ~isempty(p.path_constr)
            h = p.path_constr(X(:, i+1), U(:, i+1));
            J = J + d(i) * limit(opti, h, p.path_min, p.path_max, p.path_constr_penalty_L1, p.path_constr_penalty_L2);
        end
    end
    if ~isempty(p.x_end), opti.subject_to(X(:, end) == p.x_end), end
    opti.minimize(J)
    opti.set_initial(X, p.x_guess)
    opti.set_initial(U, repmat(p.u_ref, 1, M))
    opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'tol', 1e-10, 'bound_relax_factor', 0))
    solution = opti.solve();
    cost = solution.value(J);
    X = solution.value(X);
    U = reshape(solution.value(U), nu, M);
end

function penalty = limit(opti, z, z_min, z_max, L1, L2)
    slack = zeros(numel(z_min), 2);
    penalty = 0;
    if isfinite(L1)
        slack = opti.variable(numel(z_min), 2);
        opti.subject_to(slack(:) >= 0)
        penalty = L1 * sum(slack(:)) + L2 * sum(slack(:).^2);
    end
    for j = find(isfinite(z_min))', opti.subject_to(z(j) >= z_min(j) - slack(j, 1)), end
    for j = find(isfinite(z_max))', opti.subject_to(z(j) <= z_max(j) + slack(j, 2)), end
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
