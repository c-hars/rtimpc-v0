function p = hs110()
% Logarithmic cost, with bounds
    p.name  = 'HS110';
    p.f     = @(x) sum(log(x - 2).^2 + log(10 - x).^2) - exp(0.2*sum(log(x)));
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = 2.001*ones(10, 1);
    p.x_max = 9.999*ones(10, 1);
    p.start = 9*ones(10, 1);
    p.f_best = -45.7784697;  % Schittkowski (2008)
end
