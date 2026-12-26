function p = lit12()
    m_wet      = 1905;  m_dry = 1505;
    [alpha, T_min, T_max] = lit12_thrusters();
    t_min      = m_dry * norm([75 0 100]) / T_max;
    t_max      = (m_wet - m_dry) / (alpha * T_min);
    p.name     = 'Mars landing, minimum fuel';
    p.short_name = 'mars landing';
    p.source   = 'Blackmore, Acikmese & Scharf (2010), "Minimum-landing-error powered-descent guidance for Mars landing using convex optimization" (case 1), lander from Acikmese & Ploen (2007)';
    p.dynamics = @lit12_dyn;
    p.is_continuous_time = false;
    p.N        = 100;
    p.Ts       = 1;
    p.end_cost = @(x) m_wet - x(7);
    p.u_min    = [-Inf; -Inf; -Inf; t_min/p.N];
    p.u_max    = [Inf; Inf; Inf; t_max/p.N];
    p.x_min    = [0; -Inf(5, 1); m_dry; -Inf];
    p.path_constr = @(x, u) [u(4) - x(8)
                             sqrt(u(1:3)' * u(1:3))
                             x(1)^2 - tand(4)^2 * (x(2)^2 + x(3)^2)];
    p.path_min = [0; T_min; 0];
    p.path_max = [0; T_max; Inf];
    p.start_constr = @(x, u) sqrt(u(1:3)' * u(1:3));
    p.start_min = T_min;
    p.start_max = T_max;
    p.end_constr = @(x) x(1:6);
    p.end_min  = zeros(6, 1);
    p.end_max  = zeros(6, 1);
    p.x0       = [1500; 500; 2000; -75; 0; 100; m_wet; 0];
    p.options.HessianApproximation = 'exact';
    p.f_best   = 398.8140419;  % Blackmore et al.: 399.4

    p.guesses = {guess(p, (t_min + t_max)/2)
                 guess(p, 50)
                 guess(p, 120)
                 add_noise(guess(p, (t_min + t_max)/2), 1)
                 add_noise(guess(p, (t_min + t_max)/2), 2)};
end

function g = guess(p, time)
% Straight line to the target, hovering thrust
    s   = linspace(0, 1, p.N + 1);
    dt  = time / p.N;
    g.X = [p.x0(1:6) * (1 - s); p.x0(7) - 400*s; 0, dt * ones(1, p.N)];
    g.U = repmat([p.x0(7) * 3.7114; 0; 0; dt], 1, p.N);
end

function g = add_noise(g, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(g.X));  % the same every time
    g.X(:, 2:end) = g.X(:, 2:end) + [100; 100; 100; 10; 10; 10; 0; 0] .* noise(:, 2:end);
end
