function p = hs078()
% Nonconvex cost, nonlinear equality constraints
    p.name  = 'HS78';
    p.f     = @(x) x(1)*x(2)*x(3)*x(4)*x(5);
    p.g     = @(x) [sum(x.^2); x(2)*x(3) - 5*x(4)*x(5); x(1)^3 + x(2)^3];
    p.g_min = [10; 0; -1];
    p.g_max = [10; 0; -1];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [-2; 1.5; 2; -1; -1];
    p.f_best = -2.9197004;  % Schittkowski (2008)
end
