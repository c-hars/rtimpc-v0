function p = hs020()
% Rosenbrock's function with nonlinear constraints and bounds
    p.name  = 'HS20';
    p.f     = @(x) 100*(x(2) - x(1)^2)^2 + (1 - x(1))^2;
    p.g     = @(x) [x(1) + x(2)^2; x(1)^2 + x(2); x(1)^2 + x(2)^2];
    p.g_min = [0; 0; 1];
    p.g_max = [Inf; Inf; Inf];
    p.x_min = [-0.5; -Inf];
    p.x_max = [0.5; Inf];
    p.start = [-2; 1];
    p.f_best = 81.5 - 25*sqrt(3);  % Schittkowski (2008)
end
