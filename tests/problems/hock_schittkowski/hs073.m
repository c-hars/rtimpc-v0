function p = hs073()
% Cheapest mix of cattle feed
    p.name  = 'HS73';
    p.f     = @(x) 24.55*x(1) + 26.75*x(2) + 39*x(3) + 40.5*x(4);
    p.g     = @(x) [2.3*x(1) + 5.6*x(2) + 11.1*x(3) + 1.3*x(4)
                    12*x(1) + 11.9*x(2) + 41.8*x(3) + 52.1*x(4) - 1.645*sqrt(0.28*x(1)^2 + 0.19*x(2)^2 + 20.5*x(3)^2 + 0.62*x(4)^2)
                    x(1) + x(2) + x(3) + x(4)];
    p.g_min = [5; 21; 1];
    p.g_max = [Inf; Inf; 1];
    p.x_min = [0; 0; 0; 0];
    p.x_max = Inf(4, 1);
    p.start = [1; 1; 1; 1];
    p.f_best = 29.894378;  % Schittkowski (2008)
end
