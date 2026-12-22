function p = hs068()
% Cost-optimal inspection plan
    a = 0.0001;  b = 1;  n = 24;
    normal_cdf = @(z) 0.5 + 0.5*erf(z/sqrt(2));
    p.name  = 'HS68';
    p.f     = @(x) (a*n - x(4)*(b*(exp(x(1)) - 1) - x(3))/(exp(x(1)) - 1 + x(4)))/x(1);
    p.g     = @(x) [x(3) - 2*normal_cdf(-x(2)); x(4) - normal_cdf(-x(2) + sqrt(n)) - normal_cdf(-x(2) - sqrt(n))];
    p.g_min = [0; 0];
    p.g_max = [0; 0];
    p.x_min = [1e-4; 0; 0; 0];
    p.x_max = [100; 100; 2; 2];
    p.start = [1; 1; 1; 1];
    p.f_best = -0.920425021;  % Schittkowski (2008)
end
