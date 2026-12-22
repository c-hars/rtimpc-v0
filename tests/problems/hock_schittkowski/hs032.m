function p = hs032()
% Quadratic cost, linear equality and cubic inequality constraints
    p.name  = 'HS32';
    p.f     = @(x) (x(1) + 3*x(2) + x(3))^2 + 4*(x(1) - x(2))^2;
    p.g     = @(x) [x(1) + x(2) + x(3); 6*x(2) + 4*x(3) - x(1)^3];
    p.g_min = [1; 3];
    p.g_max = [1; Inf];
    p.x_min = [0; 0; 0];
    p.x_max = Inf(3, 1);
    p.start = [0.1; 0.7; 0.2];
    p.f_best = 1;  % Schittkowski (2008)
end
