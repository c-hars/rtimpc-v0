function p = hs015()
% Rosenbrock's function with nonlinear constraints
    p.name  = 'HS15';
    p.f     = @(x) 100*(x(2) - x(1)^2)^2 + (1 - x(1))^2;
    p.g     = @(x) [x(1)*x(2); x(1) + x(2)^2];
    p.g_min = [1; 0];
    p.g_max = [Inf; Inf];
    p.x_min = [-Inf; -Inf];
    p.x_max = [0.5; Inf];
    p.start = [-2; 1];
    p.f_best = 306.5;  % CUTEst, HS15.SIF
end
