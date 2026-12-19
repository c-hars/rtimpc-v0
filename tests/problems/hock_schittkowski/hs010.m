function p = hs010()
% Linear cost, nonlinear constraint
    p.name  = 'HS10';
    p.f     = @(x) x(1) - x(2);
    p.g     = @(x) -3*x(1)^2 + 2*x(1)*x(2) - x(2)^2 + 1;
    p.g_min = 0;
    p.g_max = Inf;
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [-10; 10];
    p.f_best = -1;  % CUTEst, HS10.SIF
end
