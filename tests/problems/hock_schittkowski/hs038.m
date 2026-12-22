function p = hs038()
% Colville's function (two linked Rosenbrock functions), with bounds
    p.name  = 'HS38';
    p.f     = @(x) 100*(x(2) - x(1)^2)^2 + (1 - x(1))^2 + 90*(x(4) - x(3)^2)^2 + (1 - x(3))^2 ...
                   + 10.1*((x(2) - 1)^2 + (x(4) - 1)^2) + 19.8*(x(2) - 1)*(x(4) - 1);
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = -10*ones(4, 1);
    p.x_max = 10*ones(4, 1);
    p.start = [-3; -1; -3; -1];
    p.f_best = 0;  % Schittkowski (2008)
end
