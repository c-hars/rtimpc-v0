function p = hs067()
% Alkylation process, solved by iteration inside the cost and constraints
    p.name  = 'HS67';
    p.f     = @cost;
    p.g     = @process;
    p.g_min = [0; 0; 85; 90; 3; 0.01; 145];
    p.g_max = [5000; 2000; 93; 95; 12; 4; 162];
    p.x_min = [1e-5; 1e-5; 1e-5];
    p.x_max = [2000; 16000; 120];
    p.start = [1745; 12000; 110];
    p.f_best = -1162.03651;  % Schittkowski (2008)
end

function f = cost(x)
    y = process(x);
    f = 5.04*x(1) + 0.035*x(2) + 10*x(3) + 3.36*y(2) - 0.063*y(1)*y(4);
end

function y = process(x)
    y2_new = 1.6*x(1);
    for k = 1:100
        y2 = y2_new;
        y3 = 1.22*y2 - x(1);
        y6 = (x(2) + y3)/x(1);
        y2_new = 0.01*x(1)*(112 + 13.167*y6 - 0.6667*y6^2);
        if abs(y2_new - y2) <= 0.001, break, end
    end
    y4_new = 93;
    for k = 1:100
        y4 = y4_new;
        y5 = 86.35 + 1.098*y6 - 0.038*y6^2 + 0.325*(y4 - 89);
        y8 = 3*y5 - 133;
        y7 = 35.82 - 0.222*y8;
        y4_new = 98000*x(3)/(y2*y7 + 1000*x(3));
        if abs(y4_new - y4) <= 0.0001, break, end
    end
    y = [y2; y3; y4; y5; y6; y7; y8];
end
