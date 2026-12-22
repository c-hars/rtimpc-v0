function p = hs060()
% Quartic cost, nonlinear equality constraint
    p.name  = 'HS60';
    p.f     = @(x) (x(1) - 1)^2 + (x(1) - x(2))^2 + (x(2) - x(3))^4;
    p.g     = @(x) x(1)*(1 + x(2)^2) + x(3)^4;
    p.g_min = 4 + 3*sqrt(2);
    p.g_max = 4 + 3*sqrt(2);
    p.x_min = -10*ones(3, 1);
    p.x_max = 10*ones(3, 1);
    p.start = [2; 2; 2];
    p.f_best = 0.0325682003;  % Schittkowski (2008)
end
