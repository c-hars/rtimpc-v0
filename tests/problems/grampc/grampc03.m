function p = grampc03()
    p.name     = 'Two robot arms carrying an object';
    p.short_name = 'two robot arms';
    p.source   = 'problem taken from GRAMPC (examples/Robot)';
    p.dynamics = @(x, u) u;
    p.N        = 19;
    p.Ts       = 10 / p.N;
    p.R        = p.Ts * eye(6);
    p.u_min    = -ones(6, 1);
    p.u_max    = ones(6, 1);
    p.path_constr = @grampc03_path;
    p.path_min = zeros(3, 1);
    p.path_max = zeros(3, 1);
    p.x0       = [pi/2; -pi/2; 0; -pi/2; pi/2; 0];
    p.x_end    = -p.x0;
    p.options.HessianApproximation = 'exact';
    p.f_best   = 10.5116560;  % lowest found by IPOPT, from 160 random guesses

    still     = zeros(6, p.N);
    hold      = repmat(p.x0, 1, p.N + 1);
    line      = p.x0 * linspace(1, -1, p.N + 1);
    p.guesses = {struct('X', hold, 'U', still)  % GRAMPC's
                 struct('X', line, 'U', still)
                 struct('X', add_noise(line, 1), 'U', still)
                 struct('X', add_noise(line, 2), 'U', still)
                 struct('X', add_noise(line, 3), 'U', still)};
end

function X = add_noise(X, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(X));  % the same every time
    X(:, 2:end) = X(:, 2:end) + 0.5 * noise(:, 2:end);
end
