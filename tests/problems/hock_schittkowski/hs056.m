function p = hs056()
% Nonconvex cost, trigonometric equality constraints
    a = asin(sqrt(1/4.2));
    b = asin(sqrt(5/7.2));
    p.name  = 'HS56';
    p.f     = @(x) -x(1)*x(2)*x(3);
    p.g     = @(x) [x(1) - 4.2*sin(x(4))^2
                    x(2) - 4.2*sin(x(5))^2
                    x(3) - 4.2*sin(x(6))^2
                    x(1) + 2*x(2) + 2*x(3) - 7.2*sin(x(7))^2];
    p.g_min = [0; 0; 0; 0];
    p.g_max = [0; 0; 0; 0];
    p.x_min = -Inf(7, 1);
    p.x_max = Inf(7, 1);
    p.start = [1; 1; 1; a; a; a; b];
    p.f_best = -3.456;  % Schittkowski (2008)
end
