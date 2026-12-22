function p = hs066()
% Linear cost, exponential constraints
    p.name  = 'HS66';
    p.f     = @(x) 0.2*x(3) - 0.8*x(1);
    p.g     = @(x) [x(2) - exp(x(1)); x(3) - exp(x(2))];
    p.g_min = [0; 0];
    p.g_max = [Inf; Inf];
    p.x_min = [0; 0; 0];
    p.x_max = [100; 100; 10];
    p.start = [0; 1.05; 2.9];
    p.f_best = 0.518163274;  % Schittkowski (2008)
end
