function p = hs037()
% Nonconvex cost, linear constraint
    p.name  = 'HS37';
    p.f     = @(x) -x(1)*x(2)*x(3);
    p.g     = @(x) x(1) + 2*x(2) + 2*x(3);
    p.g_min = 0;
    p.g_max = 72;
    p.x_min = [0; 0; 0];
    p.x_max = [42; 42; 42];
    p.start = [10; 10; 10];
    p.f_best = -3456;  % Schittkowski (2008)
end
