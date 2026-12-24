function p = lit06()
    p.name     = 'Goddard rocket, maximum height';
    p.short_name = 'goddard rocket';
    p.source   = 'Dolan, Moré & Munson (2004), "Benchmarking optimization software with COPS 3.0", with RK4 instead of the trapezoidal rule';
    p.dynamics = @lit06_dyn;
    p.is_continuous_time = false;
    p.N        = 100;
    p.Ts       = 1;
    p.end_cost = @(x) -x(1);
    p.u_min    = [0; 0];
    p.u_max    = [3.5; Inf];
    p.x_min    = [1; 0; 0.6; -Inf];
    p.x_max    = [Inf; Inf; 1; Inf];
    p.path_constr = @(x, u) u(2) - x(4);  % this step's length = the previous one's, so only the total time is free
    p.path_min = 0;
    p.path_max = 0;
    p.end_constr = @(x) x(3);
    p.end_min  = 0.6;
    p.end_max  = 0.6;
    p.x0       = [1; 0; 1; 0];
    p.options.HessianApproximation = 'exact';
    p.f_best   = -1.0128365;  % COPS: -1.01283

    p.guesses = {guess(p, 1)  % COPS's
                 guess(p, 0.2)
                 guess(p, 0.1)
                 add_noise(guess(p, 0.2), 1)
                 add_noise(guess(p, 0.2), 2)};
end

function g = guess(p, time)
    s   = linspace(0, 1, p.N + 1);
    dt  = time / p.N;
    g.X = [ones(size(s)); s .* (1 - s); 1 - 0.4 * s; 0, dt * ones(1, p.N)];
    g.U = repmat([3.5/2; dt], 1, p.N);
end

function g = add_noise(g, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(g.X));  % the same every time
    g.X(:, 2:end) = g.X(:, 2:end) + [0.001; 0.02; 0.02; 0] .* noise(:, 2:end);
end
