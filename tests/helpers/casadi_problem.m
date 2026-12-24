function [opti, X, U] = casadi_problem(p, guess)
% Poses a problem with CasADi's Opti (casadi.org)
    p = set_problem_defaults(p);
    nx = numel(p.x0);  nu = numel(p.u_min);
    options = controller(p).Optimisation;
    d = options.IntervalLengths;  % in steps of Ts
    if isempty(d), d = ones(1, p.N); end
    M = numel(d);
    if isempty(guess), guess = struct('X', p.x_guess, 'U', repmat(p.u_ref, 1, M)); end
    opti = casadi.Opti();
    X = opti.variable(nx, M + 1);
    U = opti.variable(nu, M);
    Y = p.C * X;
    y_ref = p.y_ref .* ones(1, p.N);
    x_L2 = p.x_constr_penalty_L2 .* ones(nx, p.N);
    opti.subject_to(X(:, 1) == p.x0)
    J = 0;
    for i = 1:M
        k = sum(d(1:i));  % steps from now to the end of this interval
        f = p.dynamics;
        if ~isempty(p.algebraic), f = @(x, u) p.dynamics(x, algebraic_variables(opti, p, x, u), u); end
        if ~isempty(p.parameters), f = @(x, u) p.dynamics(x, u, p.parameters(:, k - d(i) + 1)); end
        if p.is_continuous_time, x_next = integrate(opti, f, X(:, i), U(:, i), d(i) * p.Ts, options);
        else, x_next = f(X(:, i), U(:, i)); end
        opti.subject_to(X(:, i+1) == x_next)
        opti.subject_to(U(:, i) >= p.u_min)
        opti.subject_to(U(:, i) <= p.u_max)
        W = d(i) * p.Qy;
        if i == M, W = W - p.Qy + p.Qyf; end
        dy = Y(:, i+1) - y_ref(:, k);
        du = U(:, i) - p.u_ref;
        J = J + dy' * W * dy + d(i) * (du' * p.R * du + p.r' * U(:, i));
        u_change = U(:, i) - p.u_prev;
        if i > 1, u_change = U(:, i) - U(:, i-1); end
        J = J + u_change' * p.R_rate * u_change;
        limit(opti, u_change, p.rate_min, p.rate_max, Inf, 0);
        if ~isempty(p.stage_cost), J = J + d(i) * p.stage_cost(X(:, i), U(:, i)); end
        J = J + d(i) * limit(opti, X(:, i+1), p.x_min(:, k), p.x_max(:, k), p.x_constr_penalty_L1, x_L2(:, k));
        if i < M && ~isempty(p.path_constr)
            h = p.path_constr(X(:, i+1), U(:, i+1));
            J = J + d(i) * limit(opti, h, p.path_min, p.path_max, p.path_constr_penalty_L1, p.path_constr_penalty_L2);
        end
    end
    if ~isempty(p.end_cost), J = J + p.end_cost(X(:, end)); end
    if ~isempty(p.start_constr), J = J + limit(opti, p.start_constr(X(:, 1), U(:, 1)), p.start_min, p.start_max, Inf, 0); end
    if ~isempty(p.x_end), opti.subject_to(X(:, end) == p.x_end), end
    if ~isempty(p.end_constr), J = J + limit(opti, p.end_constr(X(:, end)), p.end_min, p.end_max, p.end_constr_penalty_L1, p.end_constr_penalty_L2); end
    opti.minimize(J)
    opti.set_initial(X, guess.X)
    opti.set_initial(U, guess.U)
end

function penalty = limit(opti, z, z_min, z_max, L1, L2)
    n = numel(z_min);
    L1 = L1 .* ones(n, 1);
    L2 = L2 .* ones(n, 1);
    slack = cell(n, 1);
    penalty = 0;
    for j = 1:n
        slack{j} = [0, 0];
        if ~isfinite(L1(j)), continue, end
        slack{j} = opti.variable(1, 2);
        opti.subject_to(slack{j}(:) >= 0)
        penalty = penalty + L1(j) * sum(slack{j}) + L2(j) * sum(slack{j}.^2);
    end
    fixed = z_min == z_max & ~isfinite(L1);
    for j = find(fixed)', opti.subject_to(z(j) == z_min(j)), end
    for j = find(isfinite(z_min) & ~fixed)', opti.subject_to(z(j) >= z_min(j) - slack{j}(1)), end
    for j = find(isfinite(z_max) & ~fixed)', opti.subject_to(z(j) <= z_max(j) + slack{j}(2)), end
end

function z = algebraic_variables(opti, p, x, u)
    z = opti.variable(numel(p.z_guess));
    opti.set_initial(z, p.z_guess)
    opti.subject_to(p.algebraic(x, z, u) == 0)
end

function x = integrate(opti, f, x, u, Ts, options)
    rk4 = strcmp(options.Integrator, 'rk4');
    irk = strcmp(options.Integrator, 'irk');
    if ~rk4 && ~irk, error('solve_ipopt supports rk4 and irk.'), end
    h = Ts / options.IntegratorSubsteps;
    for i = 1:options.IntegratorSubsteps
        if irk
            [A, b] = irk_coefficients(options.IRKScheme, options.IRKStages);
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

function [A, b] = irk_coefficients(scheme, stages)
    if strcmp(scheme, 'gauss-legendre'), scheme = 'legendre'; end  % CasADi's name for it
    c = casadi.collocation_points(stages, scheme)';  % stage times, as fractions of the step
    j = 1:stages;
    A = (c.^j ./ j) / c.^(j-1);
    b = (1 ./ j) / c.^(j-1);
end
