function p = hs014()
% Quadratic cost, one linear and one quadratic constraint
    p.name  = 'HS14';
    p.f     = @(x) (x(1) - 2)^2 + (x(2) - 1)^2;
    p.g     = @(x) [x(1) - 2*x(2); 0.25*x(1)^2 + x(2)^2];
    p.g_min = [-1; -Inf];
    p.g_max = [-1; 1];
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [2; 2];
    p.f_best = 9 - 23/8*sqrt(7);  % Schittkowski (2008)
end
