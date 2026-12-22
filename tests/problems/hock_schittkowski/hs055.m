function p = hs055()
% Exponential cost, linear equality constraints
    p.name  = 'HS55';
    p.f     = @(x) x(1) + 2*x(2) + 4*x(5) + exp(x(1)*x(4));
    p.g     = @(x) [x(1) + 2*x(2) + 5*x(5)
                    x(1) + x(2) + x(3)
                    x(4) + x(5) + x(6)
                    x(1) + x(4)
                    x(2) + x(5)
                    x(3) + x(6)];
    p.g_min = [6; 3; 2; 1; 2; 2];
    p.g_max = [6; 3; 2; 1; 2; 2];
    p.x_min = zeros(6, 1);
    p.x_max = [1; Inf; Inf; 1; Inf; Inf];
    p.start = [1; 2; 0; 0; 0; 2];
    p.f_best = 19/3;  % Schittkowski (2008)
end
