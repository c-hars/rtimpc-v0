function p = hs043()
% Quadratic cost and constraints
    p.name  = 'HS43';
    p.f     = @(x) x(1)^2 + x(2)^2 + 2*x(3)^2 + x(4)^2 - 5*x(1) - 5*x(2) - 21*x(3) + 7*x(4);
    p.g     = @(x) [8 - x(1)^2 - x(2)^2 - x(3)^2 - x(4)^2 - x(1) + x(2) - x(3) + x(4)
                    10 - x(1)^2 - 2*x(2)^2 - x(3)^2 - 2*x(4)^2 + x(1) + x(4)
                    5 - 2*x(1)^2 - x(2)^2 - x(3)^2 - 2*x(1) + x(2) + x(4)];
    p.g_min = [0; 0; 0];
    p.g_max = [Inf; Inf; Inf];
    p.x_min = -Inf(4, 1);
    p.x_max = Inf(4, 1);
    p.start = [0; 0; 0; 0];
    p.f_best = -44;  % CUTEst, HS43.SIF
end
