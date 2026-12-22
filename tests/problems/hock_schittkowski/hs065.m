function p = hs065()
% Quadratic cost and constraint, with bounds
    p.name  = 'HS65';
    p.f     = @(x) (x(1) - x(2))^2 + (x(1) + x(2) - 10)^2/9 + (x(3) - 5)^2;
    p.g     = @(x) x(1)^2 + x(2)^2 + x(3)^2;
    p.g_min = -Inf;
    p.g_max = 48;
    p.x_min = [-4.5; -4.5; -5];
    p.x_max = [4.5; 4.5; 5];
    p.start = [-5; 5; 0];
    p.f_best = 0.953528857;  % Schittkowski (2008)
end
