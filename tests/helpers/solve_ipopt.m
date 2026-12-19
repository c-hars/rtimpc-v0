function [cost, X, U] = solve_ipopt(p)
% Needs CasADi on the path (casadi.org)
    p = set_problem_defaults(p);
    nx = numel(p.x0);  nu = numel(p.u_min);
    options = controller(p).Optimisation;
    opti = casadi.Opti();
    X = opti.variable(nx, p.N + 1);
    U = opti.variable(nu, p.N);
    Y = p.C * X;
    opti.subject_to(X(:, 1) == p.x0)
    J = 0;
    for i = 1:p.N
        if i > 1, J = J + (Y(:, i) - p.y_ref)' * p.Qy * (Y(:, i) - p.y_ref); end
        J = J + (U(:, i) - p.u_ref)' * p.R * (U(:, i) - p.u_ref) + p.r' * U(:, i);
        opti.subject_to(X(:, i+1) == integrate(opti, p.dynamics, X(:, i), U(:, i), p.Ts, options))
        opti.subject_to(U(:, i) >= p.u_min)
        opti.subject_to(U(:, i) <= p.u_max)
        for j = find(isfinite(p.x_min(:, i)))'
            slack = 0;
            if isfinite(p.x_constr_penalty_L1)
                slack = opti.variable();
                opti.subject_to(slack >= 0)
                J = J + p.x_constr_penalty_L1 * slack + p.x_constr_penalty_L2 * slack^2;
            end
            opti.subject_to(X(j, i+1) >= p.x_min(j, i) - slack)
        end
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

function x = integrate(opti, f, x, u, Ts, options)
    rk4 = strcmp(options.Integrator, 'rk4');
    irk = strcmp(options.Integrator, 'irk') && strcmp(options.IRKScheme, 'gauss-legendre') && options.IRKStages == 2;
    if ~rk4 && ~irk, error('solve_ipopt supports rk4, and irk with 2 Gauss-Legendre stages.'), end
    h = Ts / options.IntegratorSubsteps;
    for i = 1:options.IntegratorSubsteps
        if irk
            K = opti.variable(size(x, 1), 2);
            opti.subject_to(K(:, 1) == f(x + h * (K(:, 1)/4 + K(:, 2)*(1/4 - sqrt(3)/6)), u))
            opti.subject_to(K(:, 2) == f(x + h * (K(:, 1)*(1/4 + sqrt(3)/6) + K(:, 2)/4), u))
            x = x + h/2 * (K(:, 1) + K(:, 2));
        else
            k1 = f(x, u);
            k2 = f(x + h/2 * k1, u);
            k3 = f(x + h/2 * k2, u);
            k4 = f(x + h * k3, u);
            x = x + h/6 * (k1 + 2*k2 + 2*k3 + k4);
        end
    end
end
