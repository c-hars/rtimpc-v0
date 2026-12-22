function p = hs044()
% Nonconvex quadratic cost, linear constraints
    p.name  = 'HS44';
    p.f     = @(x) x(1) - x(2) - x(3) - x(1)*x(3) + x(1)*x(4) + x(2)*x(3) - x(2)*x(4);
    p.g     = @(x) [x(1) + 2*x(2)
                    4*x(1) + x(2)
                    3*x(1) + 4*x(2)
                    2*x(3) + x(4)
                    x(3) + 2*x(4)
                    x(3) + x(4)];
    p.g_min = -Inf(6, 1);
    p.g_max = [8; 12; 12; 8; 8; 5];
    p.x_min = [0; 0; 0; 0];
    p.x_max = Inf(4, 1);
    p.start = [0; 0; 0; 0];
    p.f_best = -15;  % Schittkowski (2008)
end
