function p = hs076()
% Quadratic cost, linear constraints
    p.name  = 'HS76';
    p.f     = @(x) x(1)^2 + 0.5*x(2)^2 + x(3)^2 + 0.5*x(4)^2 - x(1)*x(3) + x(3)*x(4) - x(1) - 3*x(2) + x(3) - x(4);
    p.g     = @(x) [x(1) + 2*x(2) + x(3) + x(4); 3*x(1) + x(2) + 2*x(3) - x(4); x(2) + 4*x(3)];
    p.g_min = [-Inf; -Inf; 1.5];
    p.g_max = [5; 4; Inf];
    p.x_min = [0; 0; 0; 0];
    p.x_max = Inf(4, 1);
    p.start = [0.5; 0.5; 0.5; 0.5];
    p.f_best = -4.68181818;  % Schittkowski (2008)
end
