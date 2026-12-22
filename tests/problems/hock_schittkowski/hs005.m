function p = hs005()
% Nonconvex cost, with bounds
    p.name  = 'HS5';
    p.f     = @(x) sin(x(1) + x(2)) + (x(1) - x(2))^2 - 1.5*x(1) + 2.5*x(2) + 1;
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = [-1.5; -3];
    p.x_max = [4; 3];
    p.start = [0; 0];
    p.f_best = -sqrt(3)/2 - pi/3;  % Schittkowski (2008)
end
