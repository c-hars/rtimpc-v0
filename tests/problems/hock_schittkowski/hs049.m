function p = hs049()
% Cost is flat near the solution, linear equality constraints
    p.name  = 'HS49';
    p.f     = @(x) (x(1) - x(2))^2 + (x(3) - 1)^2 + (x(4) - 1)^4 + (x(5) - 1)^6;
    p.g     = @(x) [x(1) + x(2) + x(3) + 4*x(4); x(3) + 5*x(5)];
    p.g_min = [7; 6];
    p.g_max = [7; 6];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [10; 7; 2; -3; 0.8];
    p.f_best = 0;  % Schittkowski (2008)
end
