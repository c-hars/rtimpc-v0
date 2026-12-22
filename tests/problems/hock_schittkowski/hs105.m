function p = hs105()
% Maximum likelihood fit of three normal distributions to 235 data points
    y = [95, 105:5:220, 230:5:250]';
    count = [1; 1; 4; 4; 15; 15; 15; 13; 21; 12; 17; 4; 20; 8; 17; 8; 6; 6; 7; 4; 3; 3; 8; 1; 6; 5; 1; 7; 1; 2];
    normal = @(mean, sd) exp(-(y - mean).^2/(2*sd^2))/(sqrt(2*pi)*sd);
    p.name  = 'HS105';
    p.f     = @(x) -sum(count.*log(x(1)*normal(x(3), x(6)) + x(2)*normal(x(4), x(7)) + (1 - x(1) - x(2))*normal(x(5), x(8))));
    p.g     = @(x) x(1) + x(2);
    p.g_min = -Inf;
    p.g_max = 1;
    p.x_min = [0.001; 0.001; 100; 130; 170; 5; 5; 5];
    p.x_max = [0.499; 0.499; 180; 210; 240; 25; 25; 25];
    p.start = [0.1; 0.2; 100; 125; 175; 11.2; 13.2; 15.8];
    p.f_best = 1136.307304;  % computed with IPOPT, Schittkowski (2008) has different data
end
