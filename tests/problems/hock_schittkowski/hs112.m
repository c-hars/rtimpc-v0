function p = hs112()
% Chemical equilibrium
    c = [-6.089; -17.164; -34.054; -5.914; -24.721; -14.986; -24.1; -10.708; -26.662; -22.179];
    p.name  = 'HS112';
    p.f     = @(x) sum(x.*(c + log(x/sum(x))));
    p.g     = @(x) [x(1) + 2*x(2) + 2*x(3) + x(6) + x(10)
                    x(4) + 2*x(5) + x(6) + x(7)
                    x(3) + x(7) + x(8) + 2*x(9) + x(10)];
    p.g_min = [2; 1; 1];
    p.g_max = [2; 1; 1];
    p.x_min = 1e-6*ones(10, 1);
    p.x_max = Inf(10, 1);
    p.start = 0.1*ones(10, 1);
    p.f_best = -47.761086;  % Schittkowski (2008)
end
