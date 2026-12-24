function p = lit02()
    deg        = pi/180;
    p.name     = 'Space Shuttle re-entry';
    p.short_name = 'space shuttle';
    p.source   = 'Betts (2010), "Practical Methods for Optimal Control and Estimation ...", via JuMP (space shuttle tutorial)';
    p.dynamics = @lit02_dyn;
    p.N        = 100;
    p.Ts       = 2008 / p.N;
    p.end_cost = @(x) -x(3)/deg;  % glide as far sideways as possible (latitude)
    p.u_min    = [-90; -89] * deg;
    p.u_max    = [90; 1] * deg;
    p.x_min    = [0; -Inf; -89*deg; 1e-8; -89*deg; -Inf];
    p.x_max    = [Inf; Inf; 89*deg; Inf; 89*deg; Inf];
    p.end_constr = @(x) x([1, 4, 5]);
    p.end_min  = [0.8; 0.25; -5*deg];
    p.end_max  = p.end_min;
    p.x0       = [2.6; 0; 0; 2.56; -1*deg; 90*deg];
    p.options.IntegratorSubsteps = 4;
    p.options.HessianApproximation = 'exact';
    p.options.Regularise = 'project';
    p.f_best   = -34.14074526;  % lowest found by rtimpc and IPOPT

    x_end = [0.8; 0; 0; 0.25; -5*deg; 90*deg];
    line  = p.x0 + (x_end - p.x0) * linspace(0, 1, p.N + 1);
    still = zeros(2, p.N);
    glide = repmat([17; -45] * deg, 1, p.N);
    p.guesses = {struct('X', line, 'U', still)  % JuMP's
                 struct('X', repmat(p.x0, 1, p.N + 1), 'U', still)
                 struct('X', add_noise(line, 3), 'U', still)
                 struct('X', add_noise(line, 4), 'U', still)
                 struct('X', line, 'U', glide)};
end

function X = add_noise(X, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(X));  % the same every time
    X(:, 2:end) = X(:, 2:end) + [0.1; 0.05; 0.05; 0.1; 0.02; 0.1] .* noise(:, 2:end);
end
