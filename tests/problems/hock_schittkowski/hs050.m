function p = hs050()
% Quartic cost, linear equality constraints
    p.name  = 'HS50';
    p.f     = @(x) (x(1) - x(2))^2 + (x(2) - x(3))^2 + (x(3) - x(4))^4 + (x(4) - x(5))^2;
    p.g     = @(x) [x(1) + 2*x(2) + 3*x(3); x(2) + 2*x(3) + 3*x(4); x(3) + 2*x(4) + 3*x(5)];
    p.g_min = [6; 6; 6];
    p.g_max = [6; 6; 6];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [35; -31; 11; 5; -5];
    p.f_best = 0;  % Schittkowski (2008)
end
