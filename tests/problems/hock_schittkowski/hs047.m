function p = hs047()
% Nonconvex cost, nonlinear equality constraints
    p.name  = 'HS47';
    p.f     = @(x) (x(1) - x(2))^2 + (x(2) - x(3))^3 + (x(3) - x(4))^4 + (x(4) - x(5))^4;
    p.g     = @(x) [x(1) + x(2)^2 + x(3)^3; x(2) - x(3)^2 + x(4); x(1)*x(5)];
    p.g_min = [3; 1; 1];
    p.g_max = [3; 1; 1];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [2; sqrt(2); -1; 2 - sqrt(2); 0.5];
    p.f_best = -0.0267141827;  % computed with IPOPT, Schittkowski (2008) has (x(2) - x(3))^2
end
