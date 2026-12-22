function p = hs004()
% Cubic cost, with bounds
    p.name  = 'HS4';
    p.f     = @(x) (x(1) + 1)^3/3 + x(2);
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = [1; 0];
    p.x_max = [Inf; Inf];
    p.start = [1.125; 0.125];
    p.f_best = 8/3;  % Schittkowski (2008)
end
