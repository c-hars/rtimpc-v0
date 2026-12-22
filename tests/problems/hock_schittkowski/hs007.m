function p = hs007()
% Nonlinear cost and equality constraint
    p.name  = 'HS7';
    p.f     = @(x) log(1 + x(1)^2) - x(2);
    p.g     = @(x) (1 + x(1)^2)^2 + x(2)^2;
    p.g_min = 4;
    p.g_max = 4;
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [2; 2];
    p.f_best = -sqrt(3);  % Schittkowski (2008)
end