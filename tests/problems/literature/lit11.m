function p = lit11()
    deg        = pi/180;
    g_0        = 32.174;
    scale      = [30000; 1000; 3; 500; 1];  % YAPSS's
    p.name     = 'Supersonic aircraft, minimum time to climb';
    p.short_name = 'supersonic climb';
    p.source   = 'Bryson, Desai & Hoffman (1969), "Energy-state approximation in performance optimization of supersonic aircraft", via YAPSS (minimum time to climb example)';
    p.dynamics = @(x, u) lit11_dyn(x, u, scale);
    p.is_continuous_time = false;
    p.N        = 100;
    p.Ts       = 1;
    p.end_cost = @(x) p.N * x(5);
    p.u_min    = [-45*deg; 100/p.N];
    p.u_max    = [45*deg; 800/p.N];
    p.x_min    = [0; 1; -40*deg; 10; -Inf] ./ scale;
    p.x_max    = [69000; 2000; 40*deg; 45000/g_0; Inf] ./ scale;
    p.path_constr = @(x, u) u(2) - x(5);
    p.path_min = 0;
    p.path_max = 0;
    p.end_constr = @(x) x(1:3);
    p.end_min  = [65600; 968.148; 0] ./ scale(1:3);
    p.end_max  = p.end_min;
    p.x0       = [0; 424.26; 0; 42000/g_0; 0] ./ scale;
    p.options.HessianApproximation = 'exact';
    p.f_best   = 320.512093;

    p.guesses = {guess(p, 300, scale)  % YAPSS's
                 guess(p, 200, scale)
                 guess(p, 500, scale)
                 add_noise(guess(p, 300, scale), 1)
                 add_noise(guess(p, 300, scale), 2)};
end

function g = guess(p, time, scale)
% Straight line, at constant mass
    s   = linspace(0, 1, p.N + 1);
    dt  = time / p.N;
    g.X = [65600*s; 424.26 + (968.148 - 424.26)*s; 0*s; p.x0(4)*scale(4) + 0*s; 0, dt*ones(1, p.N)] ./ scale;
    g.U = [zeros(1, p.N); dt*ones(1, p.N)];
end

function g = add_noise(g, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(g.X));  % the same every time
    g.X(:, 2:end) = g.X(:, 2:end) + [0.05; 0.05; 0.02; 0.005; 0] .* noise(:, 2:end);
end
