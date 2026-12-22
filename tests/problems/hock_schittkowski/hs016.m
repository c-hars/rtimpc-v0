function p = hs016()
% Rosenbrock's function with nonlinear constraints and bounds
    p.name  = 'HS16';
    p.f     = @(x) 100*(x(2) - x(1)^2)^2 + (1 - x(1))^2;
    p.g     = @(x) [x(1) + x(2)^2; x(1)^2 + x(2)];
    p.g_min = [0; 0];
    p.g_max = [Inf; Inf];
    p.x_min = [-0.5; -Inf];
    p.x_max = [0.5; 1];
    p.start = [-2; 1];
    p.f_best = 0.25;  % Schittkowski (2008)
end
