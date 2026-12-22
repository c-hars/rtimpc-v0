function p = hs063()
% Nonconvex quadratic cost, one linear and one quadratic equality constraint
    p.name  = 'HS63';
    p.f     = @(x) 1000 - x(1)^2 - 2*x(2)^2 - x(3)^2 - x(1)*x(2) - x(1)*x(3);
    p.g     = @(x) [8*x(1) + 14*x(2) + 7*x(3); x(1)^2 + x(2)^2 + x(3)^2];
    p.g_min = [56; 25];
    p.g_max = [56; 25];
    p.x_min = [0; 0; 0];
    p.x_max = Inf(3, 1);
    p.start = [2; 2; 2];
    p.f_best = 961.715172;  % Schittkowski (2008)
end
