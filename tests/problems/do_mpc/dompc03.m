function p = dompc03()
    p.name     = 'Tethered kite, maximum pull';
    p.short_name = 'tethered kite';
    p.source   = 'problem taken from do-mpc (examples/kite), with RK4 instead of collocation';
    p.dynamics = @dompc03_dyn;
    p.Ts       = 0.15;
    p.N        = 80;
    p.stage_cost = @(x, u) -tether_force(x, u) / 1e4;
    p.R_rate   = 0.5;
    p.u_min    = -10;
    p.u_max    = 10;
    p.x_min    = [0; -pi/2; -pi];
    p.x_max    = [pi/2; pi/2; pi];
    h_min      = 113.01980696143585;
    p.path_constr = @(x, u) height(x) * [1; 1];
    p.path_min = [h_min; h_min - 10];  % may drop below the first at a price, never below the second
    p.path_max = [Inf; Inf];
    p.path_constr_penalty_L1 = [1e3; Inf];
    p.x0       = [0.6868659215237397; 0.8933865721442904; 0.09204130855480797];  % drawn by the example's own rule (NumPy seed 99), as are h_min, E_0 and the wind
    p.options.HessianApproximation = 'exact';
    p.f_best   = -4871.29937;  % lowest found by rtimpc and IPOPT

    still     = zeros(1, p.N);
    hold      = repmat(p.x0, 1, p.N + 1);
    p.guesses = {struct('X', hold, 'U', still)  % do-mpc's
                 struct('X', simulate(p), 'U', still)
                 struct('X', add_noise(hold, 1), 'U', still)
                 struct('X', add_noise(hold, 2), 'U', still)
                 struct('X', add_noise(hold, 3), 'U', still)};
end

function T = tether_force(x, u)
    A = 300;  rho = 1;  c = 0.028;  E_0 = 6.4642351977217514;  wind = 12.722785586307918;
    E = E_0 - c*u^2;
    T = rho*wind^2/2 * A * cos(x(1))^3 * (E + 1) * sqrt(E^2 + 1);
end

function h = height(x)
    h = 400 * sin(x(1)) * cos(x(2));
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
