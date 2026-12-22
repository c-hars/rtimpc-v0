function p = hs108()
% Bilinear cost, quadratic constraints
    p.name  = 'HS108';
    p.f     = @(x) -0.5*(x(1)*x(4) - x(2)*x(3) + x(3)*x(9) - x(5)*x(9) + x(5)*x(8) - x(6)*x(7));
    p.g     = @(x) [x(3)^2 + x(4)^2
                    x(9)^2
                    x(5)^2 + x(6)^2
                    x(1)^2 + (x(2) - x(9))^2
                    (x(1) - x(5))^2 + (x(2) - x(6))^2
                    (x(1) - x(7))^2 + (x(2) - x(8))^2
                    (x(3) - x(5))^2 + (x(4) - x(6))^2
                    (x(3) - x(7))^2 + (x(4) - x(8))^2
                    x(7)^2 + (x(8) - x(9))^2
                    x(1)*x(4) - x(2)*x(3)
                    x(3)*x(9)
                    -x(5)*x(9)
                    x(5)*x(8) - x(6)*x(7)];
    p.g_min = [-Inf(9, 1); zeros(4, 1)];
    p.g_max = [ones(9, 1); Inf(4, 1)];
    p.x_min = [-Inf(8, 1); 0];
    p.x_max = Inf(9, 1);
    p.start = ones(9, 1);
    p.f_best = -0.866025403841;  % Schittkowski (2008)
end
