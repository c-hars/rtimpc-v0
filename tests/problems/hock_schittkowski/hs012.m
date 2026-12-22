function p = hs012()
% Quadratic cost and constraint
    p.name  = 'HS12';
    p.f     = @(x) 0.5*x(1)^2 + x(2)^2 - x(1)*x(2) - 7*x(1) - 7*x(2);
    p.g     = @(x) 4*x(1)^2 + x(2)^2;
    p.g_min = -Inf;
    p.g_max = 25;
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [0; 0];
    p.f_best = -30;  % Schittkowski (2008)
end
