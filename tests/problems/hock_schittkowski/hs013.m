function p = hs013()
% Degenerate: the constraints are tangent to each other at the solution
    p.name  = 'HS13';
    p.f     = @(x) (x(1) - 2)^2 + x(2)^2;
    p.g     = @(x) (1 - x(1))^3 - x(2);
    p.g_min = 0;
    p.g_max = Inf;
    p.x_min = [0; 0];
    p.x_max = [Inf; Inf];
    p.start = [-2; -2];
    p.f_best = 1;  % CUTEst, HS13.SIF
end
