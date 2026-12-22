function p = hs027()
% Rosenbrock's function with a nonlinear equality constraint
    p.name  = 'HS27';
    p.f     = @(x) 0.01*(x(1) - 1)^2 + (x(2) - x(1)^2)^2;
    p.g     = @(x) x(1) + x(3)^2;
    p.g_min = -1;
    p.g_max = -1;
    p.x_min = -Inf(3, 1);
    p.x_max = Inf(3, 1);
    p.start = [2; 2; 2];
    p.f_best = 0.04;  % Schittkowski (2008), where the cost is scaled by 100
end
