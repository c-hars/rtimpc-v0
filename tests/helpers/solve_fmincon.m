function [cost, iterations, converged] = solve_fmincon(p, guess, max_iterations)
% Needs CasADi on the path (casadi.org), and MATLAB's Optimization Toolbox
    opti = casadi_problem(p, guess);
    z = opti.x;
    g = opti.g;
    g_min = full(opti.value(opti.lbg));
    g_max = full(opti.value(opti.ubg));
    general = false(size(g_min));
    general(casadi.detect_simple_bounds(z, opti.p, g, opti.lbg, opti.ubg) + 1) = true;  % CasADi counts from 0
    [z_min, z_max] = variable_bounds(z, g(find(~general)), g_min(~general), g_max(~general));
    equality = general & g_min == g_max;
    lower = general & ~equality & isfinite(g_min);
    upper = general & ~equality & isfinite(g_max);
    c    = [g_min(lower) - g(find(lower)); g(find(upper)) - g_max(upper)];
    c_eq = g(find(equality)) - g_min(equality);

    m    = casadi.MX.sym('m', numel(c));  % multipliers
    m_eq = casadi.MX.sym('m_eq', numel(c_eq));
    cost_fcn    = casadi.Function('cost', {z}, {opti.f, gradient(opti.f, z)});
    constr_fcn  = casadi.Function('constr', {z}, {c, c_eq, jacobian(c, z)', jacobian(c_eq, z)'});
    hessian_fcn = casadi.Function('hessian', {z, m, m_eq}, {hessian(opti.f + m' * c + m_eq' * c_eq, z)});

    options = optimoptions('fmincon', 'Display', 'off', 'MaxIterations', max_iterations, 'MaxFunctionEvaluations', Inf, ...
        'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
        'HessianFcn', @(z, multipliers) sparse(hessian_fcn(z, multipliers.ineqnonlin, multipliers.eqnonlin)));
    z_start = full(opti.value(z, opti.initial()));
    [~, cost, flag, output] = fmincon(@(z) evaluate(cost_fcn, z), z_start, [], [], [], [], z_min, z_max, @(z) evaluate(constr_fcn, z), options);
    iterations = output.iterations;
    converged = flag > 0;
end

function [z_min, z_max] = variable_bounds(z, g, g_min, g_max)
% From limits g_min <= a*z(j) + b <= g_max. CasADi's own bounds lose a limit if a variable has several
    n = numel(z);
    g_fcn = casadi.Function('g', {z}, {g, jacobian(g, z)});
    [b, A] = g_fcn(zeros(n, 1));
    [i, j, a] = find(sparse(A));
    b = full(b);
    limits = sort([g_min(i) - b(i), g_max(i) - b(i)] ./ a, 2);
    z_min = accumarray(j, limits(:, 1), [n, 1], @max, -Inf);
    z_max = accumarray(j, limits(:, 2), [n, 1], @min, Inf);
end

function varargout = evaluate(f, z)
    [varargout{1:nargout}] = f(z);
    varargout = cellfun(@sparse, varargout, 'UniformOutput', false);
    varargout{1} = full(varargout{1});
end
