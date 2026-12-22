function p = hs061()
% Quadratic cost and equality constraints
    p.name  = 'HS61';
    p.f     = @(x) 4*x(1)^2 + 2*x(2)^2 + 2*x(3)^2 - 33*x(1) + 16*x(2) - 24*x(3);
    p.g     = @(x) [3*x(1) - 2*x(2)^2; 4*x(1) - x(3)^2];
    p.g_min = [7; 11];
    p.g_max = [7; 11];
    p.x_min = -Inf(3, 1);
    p.x_max = Inf(3, 1);
    p.start = [0; 0; 0];
    p.f_best = -143.646142;  % Schittkowski (2008)
end
