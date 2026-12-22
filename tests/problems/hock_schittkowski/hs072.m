function p = hs072()
% Linear cost, starts far from the solution
    p.name  = 'HS72';
    p.f     = @(x) 1 + x(1) + x(2) + x(3) + x(4);
    p.g     = @(x) [4/x(1) + 2.25/x(2) + 1/x(3) + 0.25/x(4); 0.16/x(1) + 0.36/x(2) + 0.64/x(3) + 0.64/x(4)];
    p.g_min = [-Inf; -Inf];
    p.g_max = [0.0401; 0.010085];
    p.x_min = 0.001*ones(4, 1);
    p.x_max = [4e5; 3e5; 2e5; 1e5];
    p.start = [1; 1; 1; 1];
    p.f_best = 727.67936;  % Schittkowski (2008)
end
