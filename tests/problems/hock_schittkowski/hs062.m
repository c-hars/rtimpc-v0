function p = hs062()
% Logarithmic cost, linear equality constraint
    p.name  = 'HS62';
    p.f     = @(x) -32.174*(255*log((x(1) + x(2) + x(3) + 0.03)/(0.09*x(1) + x(2) + x(3) + 0.03)) ...
                             + 280*log((x(2) + x(3) + 0.03)/(0.07*x(2) + x(3) + 0.03)) ...
                             + 290*log((x(3) + 0.03)/(0.13*x(3) + 0.03)));
    p.g     = @(x) x(1) + x(2) + x(3);
    p.g_min = 1;
    p.g_max = 1;
    p.x_min = [0; 0; 0];
    p.x_max = [1; 1; 1];
    p.start = [0.7; 0.2; 0.1];
    p.f_best = -26272.5145;  % Schittkowski (2008)
end
