function p = hs036()
% Nonconvex cost, linear constraint
    p.name  = 'HS36';
    p.f     = @(x) -x(1)*x(2)*x(3);
    p.g     = @(x) x(1) + 2*x(2) + 2*x(3);
    p.g_min = -Inf;
    p.g_max = 72;
    p.x_min = [0; 0; 0];
    p.x_max = [20; 11; 42];
    p.start = [10; 10; 10];
    p.f_best = -3300;  % Schittkowski (2008)
end
