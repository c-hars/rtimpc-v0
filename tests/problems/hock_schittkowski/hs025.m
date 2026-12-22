function p = hs025()
% Least-squares fit to 99 points, with bounds
    y = (1:99)'/100;
    t = 25 + (-50*log(y)).^(2/3);
    p.name  = 'HS25';
    p.f     = @(x) sum((exp(-(t - x(2)).^x(3)/x(1)) - y).^2);
    p.g     = [];
    p.g_min = [];
    p.g_max = [];
    p.x_min = [0.1; 0; 0];
    p.x_max = [100; 25.6; 5];
    p.start = [100; 12.5; 3];
    p.f_best = 0;  % Schittkowski (2008)
end
