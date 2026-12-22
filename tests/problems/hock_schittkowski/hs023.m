function p = hs023()
% Quadratic cost and constraints, with bounds
    p.name  = 'HS23';
    p.f     = @(x) x(1)^2 + x(2)^2;
    p.g     = @(x) [x(1) + x(2)
                    x(1)^2 + x(2)^2
                    9*x(1)^2 + x(2)^2
                    x(1)^2 - x(2)
                    x(2)^2 - x(1)];
    p.g_min = [1; 1; 9; 0; 0];
    p.g_max = Inf(5, 1);
    p.x_min = [-50; -50];
    p.x_max = [50; 50];
    p.start = [3; 1];
    p.f_best = 2;  % Schittkowski (2008)
end
