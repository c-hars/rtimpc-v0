function p = hs001()
% Rosenbrock's function with a bound
    p.name  = 'HS1';
    p.f     = @(x) 100*(x(2) - x(1)^2)^2 + (1 - x(1))^2;
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = [-Inf; -1.5];
    p.x_max = [Inf; Inf];
    p.start = [-2; 1];
    p.f_best = 0;  % Schittkowski (2008)
end
