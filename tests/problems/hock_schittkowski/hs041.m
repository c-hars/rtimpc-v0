function p = hs041()
% Nonconvex cost, linear equality constraint
    p.name  = 'HS41';
    p.f     = @(x) 2 - x(1)*x(2)*x(3);
    p.g     = @(x) x(1) + 2*x(2) + 2*x(3) - x(4);
    p.g_min = 0;
    p.g_max = 0;
    p.x_min = [0; 0; 0; 0];
    p.x_max = [1; 1; 1; 2];
    p.start = [2; 2; 2; 2];
    p.f_best = 52/27;  % Schittkowski (2008)
end
