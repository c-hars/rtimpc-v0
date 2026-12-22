function p = hs018()
% Quadratic cost and constraints, with bounds
    p.name  = 'HS18';
    p.f     = @(x) 0.01*x(1)^2 + x(2)^2;
    p.g     = @(x) [x(1)*x(2); x(1)^2 + x(2)^2];
    p.g_min = [25; 25];
    p.g_max = [Inf; Inf];
    p.x_min = [2; 0];
    p.x_max = [50; 50];
    p.start = [2; 2];
    p.f_best = 5;  % Schittkowski (2008)
end
