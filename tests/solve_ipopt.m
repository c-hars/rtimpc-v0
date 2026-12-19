function cost = solve_ipopt(p)
% Needs CasADi on the path (casadi.org)
    nx = size(p.Qy, 1);  nu = size(p.R, 1);
    opti = casadi.Opti();
    X = opti.variable(nx, p.N + 1);
    U = opti.variable(nu, p.N);
    J = X(:, end)' * p.Qyf * X(:, end);
    opti.subject_to(X(:, 1) == p.x0)
    for i = 1:p.N
        if i > 1, J = J + X(:, i)' * p.Qy * X(:, i); end
        J = J + (U(:, i) - p.u_ref)' * p.R * (U(:, i) - p.u_ref);
        opti.subject_to(X(:, i+1) == rk4(p.dynamics, X(:, i), U(:, i), p.Ts))
        opti.subject_to(p.umin <= U(:, i) <= p.umax)
    end
    opti.minimize(J)
    opti.set_initial(X, p.x_guess)
    opti.set_initial(U, repmat(p.u_ref, 1, p.N))
    opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'tol', 1e-10))
    cost = opti.solve().value(J);
end

function x = rk4(f, x, u, h)
    k1 = f(x, u);
    k2 = f(x + h/2 * k1, u);
    k3 = f(x + h/2 * k2, u);
    k4 = f(x + h * k3, u);
    x = x + h/6 * (k1 + 2*k2 + 2*k3 + k4);
end
