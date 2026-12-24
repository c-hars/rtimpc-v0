function p = mpctools01()
    p.name     = 'Ball through a maze of holes';
    p.short_name = 'ball maze';
    p.source   = 'problem taken from MPCTools (ballmaze.py)';
    p.dynamics = @(x, u) [x(3:4); u];  % x = [position; velocity]
    p.Ts       = 0.05;
    p.N        = 75;
    p.stage_cost = @(x, u) x(1)^2 + x(2)^2;
    p.u_min    = [-1; -1];
    p.u_max    = [1; 1];
    p.x_min    = [-0.1; -0.1; -Inf; -Inf];
    p.x_max    = [2.1; 2.1; Inf; Inf];
    p.path_constr = @mpctools01_path;
    p.path_min = -Inf(9, 1);
    p.path_max = zeros(9, 1);
    p.end_constr = @(x) x(1)^2 + x(2)^2 - 0.001^2;
    p.end_min  = -Inf;
    p.end_max  = 0;
    p.x0       = [2; 2; 0; 0];
    p.options.HessianApproximation = 'exact';
    p.options.Regularise = 'project';
    p.f_best   = 228.094196;  % same as MPCTools

    hold      = repmat(p.x0, 1, p.N + 1);
    line      = p.x0 * linspace(1, 0, p.N + 1);
    still     = zeros(2, p.N);
    p.guesses = {struct('X', hold, 'U', still)  % MPCTools's
                 struct('X', line, 'U', still)
                 struct('X', add_noise(line, 1), 'U', still)
                 struct('X', add_noise(line, 2), 'U', still)
                 struct('X', add_noise(line, 3), 'U', still)};
end

function X = add_noise(X, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(X));  % the same every time
    X(:, 2:end) = X(:, 2:end) + 0.2 * noise(:, 2:end);
end
