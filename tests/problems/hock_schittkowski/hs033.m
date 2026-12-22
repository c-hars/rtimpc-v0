function p = hs033()
% Cubic cost, quadratic constraints
    p.name  = 'HS33';
    p.f     = @(x) (x(1) - 1)*(x(1) - 2)*(x(1) - 3) + x(3);
    p.g     = @(x) [x(3)^2 - x(1)^2 - x(2)^2; x(1)^2 + x(2)^2 + x(3)^2];
    p.g_min = [0; 4];
    p.g_max = [Inf; Inf];
    p.x_min = [0; 0; 0];
    p.x_max = [Inf; Inf; 5];
    p.start = [0; 0; 3];
    p.f_best = sqrt(2) - 6;  % Schittkowski (2008)
end
