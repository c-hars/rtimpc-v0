function p = lit05()
    p.name     = 'Hang glider, maximum distance';
    p.short_name = 'hang glider';
    p.source   = 'Dolan, Moré & Munson (2004), "Benchmarking optimization software with COPS 3.0", with RK4 instead of the trapezoidal rule';
    p.dynamics = @lit05_dyn;
    p.is_continuous_time = false;
    p.N        = 100;
    p.Ts       = 1;
    p.end_cost = @(x) -x(1);
    p.u_min    = [0; 0];
    p.u_max    = [1.4; Inf];
    p.x_min    = [0; -Inf; 0; -Inf; -Inf];
    p.path_constr = @(x, u) u(2) - x(5);  % this step's length = the previous one's, so only the total time is free
    p.path_min = 0;
    p.path_max = 0;
    p.end_constr = @(x) x(2:4);
    p.end_min  = [900; 13.23; -1.288];
    p.end_max  = p.end_min;
    p.x0       = [0; 1000; 13.23; -1.288; 0];
    p.options.HessianApproximation = 'exact';
    p.f_best   = -1247.69634;  % lowest found by all solvers; tends to -1247.98 on finer grids (COPS: -1247.97)

    p.guesses = {guess(p, 13.23, 1)  % COPS's
                 guess(p, 1250, 100)
                 guess(p, 1000, 100)
                 add_noise(guess(p, 1250, 100), 1)
                 add_noise(guess(p, 1250, 100), 2)};
end

function g = guess(p, distance, time)
% Straight line, at constant speed
    s   = linspace(0, 1, p.N + 1);
    dt  = time / p.N;
    g.X = [distance * s; 1000 - 100 * s; 13.23 * ones(size(s)); -1.288 * ones(size(s)); 0, dt * ones(1, p.N)];
    g.U = repmat([1.4/2; dt], 1, p.N);
end

function g = add_noise(g, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(g.X));  % the same every time
    g.X(:, 2:end) = g.X(:, 2:end) + [20; 10; 1; 1; 0] .* noise(:, 2:end);
end
