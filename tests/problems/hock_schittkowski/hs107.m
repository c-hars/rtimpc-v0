function p = hs107()
% Power network scheduling
% x = [power made at 1, 2; reactive power at 1, 2; voltages at 1, 2, 3; angles at 2, 3]
    c = 48.4/50.176 * sin(0.25);
    d = 48.4/50.176 * cos(0.25);
    p.name  = 'HS107';
    p.f     = @(x) 3000*x(1) + 1000*x(1)^3 + 2000*x(2) + 666.667*x(2)^3;
    p.g     = @(x) [0.4 - x(1) + 2*c*x(5)^2 - x(5)*x(6)*(d*sin(x(8)) + c*cos(x(8))) - x(5)*x(7)*(d*sin(x(9)) + c*cos(x(9)))
                    0.4 - x(2) + 2*c*x(6)^2 + x(5)*x(6)*(d*sin(x(8)) - c*cos(x(8))) + x(6)*x(7)*(d*sin(x(8)-x(9)) - c*cos(x(8)-x(9)))
                    0.8 + 2*c*x(7)^2 + x(5)*x(7)*(d*sin(x(9)) - c*cos(x(9))) - x(6)*x(7)*(d*sin(x(8)-x(9)) + c*cos(x(8)-x(9)))
                    0.2 - x(3) + 2*d*x(5)^2 + x(5)*x(6)*(c*sin(x(8)) - d*cos(x(8))) + x(5)*x(7)*(c*sin(x(9)) - d*cos(x(9)))
                    0.2 - x(4) + 2*d*x(6)^2 - x(5)*x(6)*(c*sin(x(8)) + d*cos(x(8))) - x(6)*x(7)*(c*sin(x(8)-x(9)) + d*cos(x(8)-x(9)))
                    -0.337 + 2*d*x(7)^2 - x(5)*x(7)*(c*sin(x(9)) + d*cos(x(9))) + x(6)*x(7)*(c*sin(x(8)-x(9)) - d*cos(x(8)-x(9)))];
    p.g_min = zeros(6, 1);
    p.g_max = zeros(6, 1);
    p.x_min = [0; 0; -Inf; -Inf; 0.90909; 0.90909; 0.90909; -Inf; -Inf];
    p.x_max = [Inf; Inf; Inf; Inf; 1.0909; 1.0909; 1.0909; Inf; Inf];
    p.start = [0.8; 0.8; 0.2; 0.2; 1.0454; 1.0454; 1.0454; 0; 0];
    p.f_best = 5055.011803;  % CUTEst, HS107.SIF
end
