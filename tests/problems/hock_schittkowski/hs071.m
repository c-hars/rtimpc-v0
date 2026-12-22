function p = hs071()
% Nonlinear cost and constraints (used in IPOPT's demo)
    p.name  = 'HS71';
    p.f     = @(x) x(1)*x(4)*(x(1) + x(2) + x(3)) + x(3);
    p.g     = @(x) [x(1)*x(2)*x(3)*x(4); sum(x.^2)];
    p.g_min = [25; 40];
    p.g_max = [Inf; 40];
    p.x_min = [1; 1; 1; 1];
    p.x_max = [5; 5; 5; 5];
    p.start = [1; 5; 5; 1];
    p.f_best = 17.0140173;  % CUTEst, HS71.SIF
end
