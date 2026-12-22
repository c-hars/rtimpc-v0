function p = hs003()
% Badly scaled quadratic cost, with a bound
    p.name  = 'HS3';
    p.f     = @(x) x(2) + 1e-5*(x(2) - x(1))^2;
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = [-Inf; 0];
    p.x_max = [Inf; Inf];
    p.start = [10; 1];
    p.f_best = 0;  % Schittkowski (2008)
end
