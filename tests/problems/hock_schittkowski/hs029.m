function p = hs029()
% Nonconvex cost, nonlinear constraint
    p.name  = 'HS29';
    p.f     = @(x) -x(1)*x(2)*x(3);
    p.g     = @(x) -x(1)^2 - 2*x(2)^2 - 4*x(3)^2;
    p.g_min = -48;
    p.g_max = Inf;
    p.x_min = -Inf(3, 1);
    p.x_max = Inf(3, 1);
    p.start = [1; 1; 1];
    p.f_best = -22.6274169;  % CUTEst, HS29.SIF
end
