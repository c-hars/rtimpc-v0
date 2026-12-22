function p = hs087()
% Electrical network, the cost jumps at x(1) = 300 and x(2) = 100, 200
    b = 1.48477;  % CUTEst has 1.48577, but the published best cost needs 1.48477
    a = 131.078;  c = 0.90798;  d = 1.47588;
    p.name  = 'HS87';
    p.f     = @(x) (30 + (x(1) >= 300))*x(1) + (28 + (x(2) >= 100) + (x(2) >= 200))*x(2);
    p.g     = @(x) [300 - x(1) - x(3)*x(4)/a*cos(b - x(6)) + c/a*x(3)^2*cos(d)
                    -x(2) - x(3)*x(4)/a*cos(b + x(6)) + c/a*x(4)^2*cos(d)
                    -x(5) - x(3)*x(4)/a*sin(b + x(6)) + c/a*x(4)^2*sin(d)
                    200 - x(3)*x(4)/a*sin(b - x(6)) + c/a*x(3)^2*sin(d)];
    p.g_min = [0; 0; 0; 0];
    p.g_max = [0; 0; 0; 0];
    p.x_min = [0; 0; 340; 340; -1000; 0];
    p.x_max = [400; 1000; 420; 420; 10000; 0.5236];
    p.start = [390; 1000; 419.5; 340.5; 198.175; 0.5];
    p.f_best = 8927.59773;  % Schittkowski (2008)
end
