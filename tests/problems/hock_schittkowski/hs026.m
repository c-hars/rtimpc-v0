function p = hs026()
% Quartic cost, nonlinear equality constraint
    p.name  = 'HS26';
    p.f     = @(x) (x(1) - x(2))^2 + (x(2) - x(3))^4;
    p.g     = @(x) (1 + x(2)^2)*x(1) + x(3)^4;
    p.g_min = 3;
    p.g_max = 3;
    p.x_min = -Inf(3, 1);
    p.x_max = Inf(3, 1);
    p.start = [-2.6; 2; 2];
    p.f_best = 0;  % Schittkowski (2008)
end
