function p = hs006()
% Quadratic cost, nonlinear equality constraint
    p.name  = 'HS6';
    p.f     = @(x) (1 - x(1))^2;
    p.g     = @(x) 10*(x(2) - x(1)^2);
    p.g_min = 0;
    p.g_max = 0;
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [-1.2; 1];
    p.f_best = 0;  % Schittkowski (2008)
end
