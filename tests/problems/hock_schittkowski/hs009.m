function p = hs009()
% Periodic cost (many solutions), linear equality constraint
    p.name  = 'HS9';
    p.f     = @(x) sin(pi*x(1)/12) * cos(pi*x(2)/16);
    p.g     = @(x) 4*x(1) - 3*x(2);
    p.g_min = 0;
    p.g_max = 0;
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [0; 0];
    p.f_best = -0.5;  % Schittkowski (2008)
end
