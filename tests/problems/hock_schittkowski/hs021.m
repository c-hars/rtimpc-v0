function p = hs021()
% Quadratic cost, linear constraint
    p.name  = 'HS21';
    p.f     = @(x) 0.01*x(1)^2 + x(2)^2 - 100;
    p.g     = @(x) 10*x(1) - x(2);
    p.g_min = 10;
    p.g_max = Inf;
    p.x_min = [2; -50];
    p.x_max = [50; 50];
    p.start = [-1; -1];
    p.f_best = -99.96;  % Schittkowski (2008)
end
