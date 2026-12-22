function p = hs045()
% Nonconvex cost, with bounds
    p.name  = 'HS45';
    p.f     = @(x) 2 - x(1)*x(2)*x(3)*x(4)*x(5)/120;
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = zeros(5, 1);
    p.x_max = [1; 2; 3; 4; 5];
    p.start = [2; 2; 2; 2; 2];
    p.f_best = 1;  % Schittkowski (2008)
end
