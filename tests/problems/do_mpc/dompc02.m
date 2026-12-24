function p = dompc02()
    p.name     = 'Double pendulum swing-up past an obstacle';
    p.short_name = 'double pendulum';
    p.source   = 'problem taken from do-mpc (examples/double_inverted_pendulum), with RK4 instead of collocation';
    p.dynamics = @dompc02_dyn;
    p.Ts       = 0.04;
    p.N        = 100;
    p.stage_cost = @(x, u) -potential(x) + 10*(x(1) + 0.8)^2;  % cart to -0.8
    p.end_cost = @(x) kinetic(x) - potential(x);
    p.R_rate   = 0.1;
    p.u_min    = -4;
    p.u_max    = 4;
    p.path_constr = @dompc02_path;
    p.path_min = [0; 0; 0];
    p.path_max = [Inf; Inf; Inf];
    p.x0       = [0; 0.9*pi; 0.9*pi; 0; 0; 0];
    p.options.IntegratorSubsteps = 4;
    p.options.Regularise = 'project';
    p.f_best   = 110.295081;  % lowest found by rtimpc, acados and IPOPT

    still     = zeros(1, p.N);
    hold      = repmat(p.x0, 1, p.N + 1);
    line      = @(angle) p.x0 + ([-0.8; angle; angle; 0; 0; 0] - p.x0) * linspace(0, 1, p.N + 1);
    p.guesses = {struct('X', hold, 'U', still)        % do-mpc's
                 struct('X', line(0), 'U', still)     % to upright
                 struct('X', line(2*pi), 'U', still)  % to upright, the other way round
                 struct('X', simulate(p), 'U', still)
                 struct('X', add_noise(hold, 1), 'U', still)
                 struct('X', add_noise(hold, 2), 'U', still)};
end

function E = potential(x)
    m1 = 0.2;  m2 = 0.2;  L1 = 0.5;  l1 = 0.25;  l2 = 0.25;  g = 9.80665;
    E = m1*g*l1*cos(x(2)) + m2*g*(L1*cos(x(2)) + l2*cos(x(3)));
end

function E = kinetic(x)
    m0 = 0.6;  m1 = 0.2;  m2 = 0.2;  L1 = 0.5;  l1 = 0.25;  l2 = 0.25;  J1 = m1*l1^2/3;  J2 = m2*l2^2/3;
    v = x(4);  w1 = x(5);  w2 = x(6);
    cart = 1/2*m0*v^2;
    rod1 = 1/2*m1*((v + l1*w1*cos(x(2)))^2 + (l1*w1*sin(x(2)))^2) + 1/2*J1*w1^2;
    rod2 = 1/2*m2*((v + L1*w1*cos(x(2)) + l2*w2*cos(x(3)))^2 + (L1*w1*sin(x(2)) + l2*w2*sin(x(3)))^2) + 1/2*J2*w1^2;  % w1, as in do-mpc
    E = cart + rod1 + rod2;
end

function X = simulate(p)
% No input
    X = p.x0;
    for k = 1:p.N
        [~, x] = ode45(@(t, x) p.dynamics(x, 0), [0, p.Ts], X(:, k));
        X(:, k+1) = x(end, :)';
    end
end

function X = add_noise(X, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(X));  % the same every time
    X(:, 2:end) = X(:, 2:end) + 0.05 * noise(:, 2:end);
end
