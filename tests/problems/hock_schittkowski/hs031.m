function p = hs031()
% Quadratic cost and constraint, with bounds
    p.name  = 'HS31';
    p.f     = @(x) 9*x(1)^2 + x(2)^2 + 9*x(3)^2;
    p.g     = @(x) x(1)*x(2);
    p.g_min = 1;
    p.g_max = Inf;
    p.x_min = [-10; 1; -10];
    p.x_max = [10; 10; 1];
    p.start = [1; 1; 1];
    p.f_best = 6;  % Schittkowski (2008)
end
