function p = hs030()
% Quadratic cost and constraint, with bounds
    p.name  = 'HS30';
    p.f     = @(x) x(1)^2 + x(2)^2 + x(3)^2;
    p.g     = @(x) x(1)^2 + x(2)^2;
    p.g_min = 1;
    p.g_max = Inf;
    p.x_min = [1; -10; -10];
    p.x_max = [10; 10; 10];
    p.start = [1; 1; 1];
    p.f_best = 1;  % Schittkowski (2008)
end
