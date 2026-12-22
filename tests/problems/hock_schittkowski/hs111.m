function p = hs111()
% Chemical equilibrium, HS112 in terms of log(x)
    c = [-6.089; -17.164; -34.054; -5.914; -24.721; -14.986; -24.1; -10.708; -26.662; -22.179];
    p.name  = 'HS111';
    p.f     = @(x) sum(exp(x).*(c + x - log(sum(exp(x)))));
    p.g     = @(x) [exp(x(1)) + 2*exp(x(2)) + 2*exp(x(3)) + exp(x(6)) + exp(x(10))
                    exp(x(4)) + 2*exp(x(5)) + exp(x(6)) + exp(x(7))
                    exp(x(3)) + exp(x(7)) + exp(x(8)) + 2*exp(x(9)) + exp(x(10))];
    p.g_min = [2; 1; 1];
    p.g_max = [2; 1; 1];
    p.x_min = -100*ones(10, 1);
    p.x_max = 100*ones(10, 1);
    p.start = -2.3*ones(10, 1);
    p.f_best = -47.7610903;  % Schittkowski (2008)
end
