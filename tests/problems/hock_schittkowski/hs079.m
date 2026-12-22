function p = hs079()
% Quartic cost, nonlinear equality constraints
    p.name  = 'HS79';
    p.f     = @(x) (x(1) - 1)^2 + (x(1) - x(2))^2 + (x(2) - x(3))^2 + (x(3) - x(4))^4 + (x(4) - x(5))^4;
    p.g     = @(x) [x(1) + x(2)^2 + x(3)^3; x(2) - x(3)^2 + x(4); x(1)*x(5)];
    p.g_min = [2 + 3*sqrt(2); -2 + 2*sqrt(2); 2];
    p.g_max = [2 + 3*sqrt(2); -2 + 2*sqrt(2); 2];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [2; 2; 2; 2; 2];
    p.f_best = 0.0787768209;  % Schittkowski (2008)
end
