function p = hs042()
% Quadratic cost, one linear and one quadratic equality constraint
    p.name  = 'HS42';
    p.f     = @(x) (x(1) - 1)^2 + (x(2) - 2)^2 + (x(3) - 3)^2 + (x(4) - 4)^2;
    p.g     = @(x) [x(1); x(3)^2 + x(4)^2];
    p.g_min = [2; 2];
    p.g_max = [2; 2];
    p.x_min = -Inf(4, 1);
    p.x_max = Inf(4, 1);
    p.start = [1; 1; 1; 1];
    p.f_best = 28 - 10*sqrt(2);  % Schittkowski (2008)
end
