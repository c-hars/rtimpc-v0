function p = hs058()
% Rosenbrock's function with nonlinear constraints and bounds (not in CUTEst)
    p.name  = 'HS58';
    p.f     = @(x) 100*(x(2) - x(1)^2)^2 + (1 - x(1))^2;
    p.g     = @(x) [x(2)^2 - x(1); x(1)^2 - x(2); x(1)^2 + x(2)^2];
    p.g_min = [0; 0; 1];
    p.g_max = [Inf; Inf; Inf];
    p.x_min = [-2; -Inf];
    p.x_max = [0.5; Inf];
    p.start = [-2; 1];
    p.f_best = (1 + sqrt((sqrt(5) - 1)/2))^2;  % exact, Schittkowski (2008) gives 3.19033355
end
