function p = hs035()
% Quadratic cost, linear constraint
    p.name  = 'HS35';
    p.f     = @(x) 9 - 8*x(1) - 6*x(2) - 4*x(3) + 2*x(1)^2 + 2*x(2)^2 + x(3)^2 + 2*x(1)*x(2) + 2*x(1)*x(3);
    p.g     = @(x) x(1) + x(2) + 2*x(3);
    p.g_min = -Inf;
    p.g_max = 3;
    p.x_min = [0; 0; 0];
    p.x_max = Inf(3, 1);
    p.start = [0.5; 0.5; 0.5];
    p.f_best = 1/9;  % Schittkowski (2008)
end
