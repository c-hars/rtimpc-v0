function p = hs118()
% Quadratic cost, linear constraints, 15 variables
    a = repmat([2.3; 1.7; 2.2], 5, 1);
    b = repmat([1e-4; 1e-4; 1.5e-4], 5, 1);
    p.name  = 'HS118';
    p.f     = @(x) sum(a.*x + b.*x.^2);
    p.g     = @(x) [x(4:15) - x(1:12); x(1:3:13) + x(2:3:14) + x(3:3:15)];
    p.g_min = [-7*ones(12, 1); 60; 50; 70; 85; 100];
    p.g_max = [repmat([6; 7; 6], 4, 1); Inf(5, 1)];
    p.x_min = [8; 43; 3; zeros(12, 1)];
    p.x_max = [21; 57; 16; repmat([90; 120; 60], 4, 1)];
    p.start = [20; 55; 15; repmat([20; 60; 20], 4, 1)];
    p.f_best = 664.82045;  % Schittkowski (2008)
end
