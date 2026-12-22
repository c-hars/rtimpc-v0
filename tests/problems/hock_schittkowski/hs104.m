function p = hs104()
% Fractional powers in the cost and constraints
    cost = @(x) 0.4*(x(1)/x(7))^0.67 + 0.4*(x(2)/x(8))^0.67 + 10 - x(1) - x(2);
    p.name  = 'HS104';
    p.f     = @(x) cost(x);
    p.g     = @(x) [0.0588*x(5)*x(7) + 0.1*x(1)
                    0.0588*x(6)*x(8) + 0.1*x(1) + 0.1*x(2)
                    (4*x(3) + 2*x(3)^-0.71)/x(5) + 0.0588*x(3)^-1.3*x(7)
                    (4*x(4) + 2*x(4)^-0.71)/x(6) + 0.0588*x(4)^-1.3*x(8)
                    cost(x)];
    p.g_min = [-Inf; -Inf; -Inf; -Inf; 1];
    p.g_max = [1; 1; 1; 1; 4.2];
    p.x_min = 0.1*ones(8, 1);
    p.x_max = 10*ones(8, 1);
    p.start = [6; 3; 0.4; 0.2; 6; 6; 1; 0.5];
    p.f_best = 3.95116344;  % Schittkowski (2008)
end
