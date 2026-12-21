function p = hs039()
% Linear cost, nonlinear equality constraints
    p.name  = 'HS39';
    p.f     = @(x) -x(1);
    p.g     = @(x) [x(2) - x(1)^3 - x(3)^2; -x(2) + x(1)^2 - x(4)^2];
    p.g_min = [0; 0];
    p.g_max = [0; 0];
    p.x_min = -Inf(4, 1);
    p.x_max = Inf(4, 1);
    p.start = [2; 2; 2; 2];
    p.f_best = -1;  % CUTEst, HS39.SIF
end
