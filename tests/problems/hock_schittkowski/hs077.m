function p = hs077()
% Cost of degree 6, nonlinear equality constraints
    p.name  = 'HS77';
    p.f     = @(x) (x(1) - 1)^2 + (x(1) - x(2))^2 + (x(3) - 1)^2 + (x(4) - 1)^4 + (x(5) - 1)^6;
    p.g     = @(x) [x(1)^2*x(4) + sin(x(4) - x(5)); x(2) + x(3)^4*x(4)^2];
    p.g_min = [2*sqrt(2); 8 + sqrt(2)];
    p.g_max = [2*sqrt(2); 8 + sqrt(2)];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [2; 2; 2; 2; 2];
    p.f_best = 0.24150513;  % Schittkowski (2008)
end
