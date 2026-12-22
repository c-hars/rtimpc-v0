function p = hs046()
% Cost is flat near the solution, nonlinear equality constraints
    p.name  = 'HS46';
    p.f     = @(x) (x(1) - x(2))^2 + (x(3) - 1)^2 + (x(4) - 1)^4 + (x(5) - 1)^6;
    p.g     = @(x) [x(1)^2*x(4) + sin(x(4) - x(5)); x(2) + x(3)^4*x(4)^2];
    p.g_min = [1; 2];
    p.g_max = [1; 2];
    p.x_min = -Inf(5, 1);
    p.x_max = Inf(5, 1);
    p.start = [sqrt(2)/2; 1.75; 0.5; 2; 2];
    p.f_best = 0;  % Schittkowski (2008)
end
