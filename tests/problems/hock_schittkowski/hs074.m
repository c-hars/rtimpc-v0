function p = hs074()
% Cubic cost, trigonometric equality constraints
    p.name  = 'HS74';
    p.f     = @(x) 3*x(1) + 1e-6*x(1)^3 + 2*x(2) + 2e-6/3*x(2)^3;
    p.g     = @(x) [x(4) - x(3)
                    1000*sin(-x(3) - 0.25) + 1000*sin(-x(4) - 0.25) + 894.8 - x(1)
                    1000*sin(x(3) - 0.25) + 1000*sin(x(3) - x(4) - 0.25) + 894.8 - x(2)
                    1000*sin(x(4) - 0.25) + 1000*sin(x(4) - x(3) - 0.25) + 1294.8];
    p.g_min = [-0.55; 0; 0; 0];
    p.g_max = [0.55; 0; 0; 0];
    p.x_min = [0; 0; -0.55; -0.55];
    p.x_max = [1200; 1200; 0.55; 0.55];
    p.start = [0; 0; 0; 0];
    p.f_best = 5126.4981;  % Schittkowski (2008)
end
