function p = hs022()
% Quadratic cost, one linear and one quadratic constraint
    p.name  = 'HS22';
    p.f     = @(x) (x(1) - 2)^2 + (x(2) - 1)^2;
    p.g     = @(x) [x(1) + x(2); x(2) - x(1)^2];
    p.g_min = [-Inf; 0];
    p.g_max = [2; Inf];
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [2; 2];
    p.f_best = 1;  % Schittkowski (2008)
end
