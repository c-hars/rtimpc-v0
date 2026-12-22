function p = hs080()
% Exponential cost, nonlinear equality constraints, with bounds
    p.name  = 'HS80';
    p.f     = @(x) exp(x(1)*x(2)*x(3)*x(4)*x(5));
    p.g     = @(x) [sum(x.^2); x(2)*x(3) - 5*x(4)*x(5); x(1)^3 + x(2)^3];
    p.g_min = [10; 0; -1];
    p.g_max = [10; 0; -1];
    p.x_min = [-2.3; -2.3; -3.2; -3.2; -3.2];
    p.x_max = [2.3; 2.3; 3.2; 3.2; 3.2];
    p.start = [-2; 2; 2; -1; -1];
    p.f_best = 0.0539498478;  % Schittkowski (2008)
end
