function p = matlab02()
    p.name     = 'Truck and trailer, reverse parking';
    p.short_name = 'truck and trailer';
    p.source   = 'problem taken from MPC Toolbox (Truck and Trailer Automatic Parking Using Multistage Nonlinear MPC), with RK4 instead of the trapezoidal rule';
    p.dynamics = @matlab02_dyn;
    p.Ts       = 0.5;
    p.N        = 40;
    p.R        = eye(2);
    p.u_min    = [-pi/4; -10];
    p.u_max    = [pi/4; 10];
    p.x_min    = [-Inf; -Inf; -Inf; -pi/2];
    p.x_max    = [Inf; Inf; Inf; pi/2];
    p.path_constr = @matlab02_path;
    p.path_min = ones(4, 1);
    p.path_max = Inf(4, 1);
    p.x0       = [0; 0; 0; 0];
    p.x_end    = [0; -25; pi/2; 0];
    p.f_limit  = 250;  % many local solutions: IPOPT and fmincon find 185 to 241 from these guesses

    above     = guess(p, [0; 10; pi/4; 0]);
    p.guesses = {above  % MATLAB's
                 guess(p, (p.x0 + p.x_end)/2)
                 add_noise(above, 1)
                 add_noise(above, 2)
                 add_noise(above, 3)};
end

function g = guess(p, middle)
% Straight lines from the start to the middle, then to the end
    g.X = [p.x0 + (middle - p.x0) * linspace(0, 1, p.N/2), middle + (p.x_end - middle) * linspace(0, 1, p.N/2 + 1)];
    g.U = zeros(2, p.N);
end

function g = add_noise(g, seed)
    noise = randn(RandStream('mt19937ar', 'Seed', seed), size(g.X));  % the same every time
    g.X(:, 2:end) = g.X(:, 2:end) + [2; 2; 0.2; 0.2] .* noise(:, 2:end);
end
