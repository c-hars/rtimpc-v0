function p = hs008()
% Constant cost, so only the two equations need solving
    p.name  = 'HS8';
    p.f     = @(x) -1;
    p.g     = @(x) [x(1)^2 + x(2)^2; x(1)*x(2)];
    p.g_min = [25; 9];
    p.g_max = [25; 9];
    p.x_min = [-Inf; -Inf];
    p.x_max = [Inf; Inf];
    p.start = [2; 1];
    p.f_best = -1;  % Schittkowski (2008)
end
