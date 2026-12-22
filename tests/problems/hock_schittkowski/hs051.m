function p = hs051()
% Quadratic cost, linear equality constraints
    p.name  = 'HS51';
    p.f     = @(x) (x(1) - x(2))^2 + (x(2) + x(3) - 2)^2 + (x(4) - 1)^2 + (x(5) - 1)^2;
    p.g     = @(x) [x(1) + 3*x(2); x(3) + x(4) - 2*x(5); x(2) - x(5)];
    p.g_min = [4; 0; 0];
    p.g_max = [4; 0; 0];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [2.5; 0.5; 2; -1; 0.5];
    p.f_best = 0;  % Schittkowski (2008)
end
