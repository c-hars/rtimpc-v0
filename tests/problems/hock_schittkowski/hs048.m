function p = hs048()
% Quadratic cost, linear equality constraints
    p.name  = 'HS48';
    p.f     = @(x) (x(1) - 1)^2 + (x(2) - x(3))^2 + (x(4) - x(5))^2;
    p.g     = @(x) [x(1) + x(2) + x(3) + x(4) + x(5); x(3) - 2*x(4) - 2*x(5)];
    p.g_min = [5; -3];
    p.g_max = [5; -3];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [3; 5; -3; 2; -2];
    p.f_best = 0;  % Schittkowski (2008)
end
