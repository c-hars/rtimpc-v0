function p = hs081()
% HS80 with an extra cost term that is 0 at the solution
    p.name  = 'HS81';
    p.f     = @(x) exp(x(1)*x(2)*x(3)*x(4)*x(5)) - 0.5*(x(1)^3 + x(2)^3 + 1)^2;
    p.g     = @(x) [sum(x.^2); x(2)*x(3) - 5*x(4)*x(5); x(1)^3 + x(2)^3];
    p.g_min = [10; 0; -1];
    p.g_max = [10; 0; -1];
    p.x_min = [-2.3; -2.3; -3.2; -3.2; -3.2];
    p.x_max = [2.3; 2.3; 3.2; 3.2; 3.2];
    p.start = [-2; 2; 2; -1; -1];
    p.f_best = 0.0539498478;  % Schittkowski (2008)
end
