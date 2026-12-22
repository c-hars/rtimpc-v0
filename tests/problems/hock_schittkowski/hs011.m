function p = hs011()
% Quadratic cost and constraint
    p.name  = 'HS11';
    p.f     = @(x) (x(1) - 5)^2 + x(2)^2 - 25;
    p.g     = @(x) x(2) - x(1)^2;
    p.g_min = 0;
    p.g_max = Inf;
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [4.9; 0.1];
    p.f_best = -8.4984642;  % Schittkowski (2008)
end
