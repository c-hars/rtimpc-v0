function p = hs019()
% Cubic cost, quadratic constraints
    p.name  = 'HS19';
    p.f     = @(x) (x(1) - 10)^3 + (x(2) - 20)^3;
    p.g     = @(x) [(x(1) - 5)^2 + (x(2) - 5)^2; (x(1) - 6)^2 + (x(2) - 5)^2];
    p.g_min = [100; -Inf];
    p.g_max = [Inf; 82.81];
    p.x_min = [13; 0];
    p.x_max = [100; 100];
    p.start = [20.1; 5.84];
    p.f_best = -6961.81388;  % Schittkowski (2008)
end
