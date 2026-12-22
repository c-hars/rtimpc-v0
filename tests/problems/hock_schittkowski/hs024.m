function p = hs024()
% Nonconvex cost, linear constraints
    p.name  = 'HS24';
    p.f     = @(x) ((x(1) - 3)^2 - 9) * x(2)^3 / (27*sqrt(3));
    p.g     = @(x) [x(1)/sqrt(3) - x(2); x(1) + sqrt(3)*x(2)];
    p.g_min = [0; 0];
    p.g_max = [Inf; 6];
    p.x_min = [0; 0];
    p.x_max = [Inf; Inf];
    p.start = [1; 0.5];
    p.f_best = -1;  % Schittkowski (2008)
end
