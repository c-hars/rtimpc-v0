function p = hs028()
% Quadratic cost, linear equality constraint
    p.name  = 'HS28';
    p.f     = @(x) (x(1) + x(2))^2 + (x(2) + x(3))^2;
    p.g     = @(x) x(1) + 2*x(2) + 3*x(3);
    p.g_min = 1;
    p.g_max = 1;
    p.x_min = -Inf(3, 1);
    p.x_max = Inf(3, 1);
    p.start = [-4; 1; 1];
    p.f_best = 0;  % Schittkowski (2008)
end
