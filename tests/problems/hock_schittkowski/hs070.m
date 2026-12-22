function p = hs070()
% Least-squares fit of two gamma distributions to 19 measurements
    y = [0.00189 0.1038 0.268 0.506 0.577 0.604 0.725 0.898 0.947 0.845 0.702 0.528 0.385 0.257 0.159 0.0869 0.0453 0.01509 0.00189]';
    t = [0.1, 1:18]'/7.658;
    r = @(x) x(3) + (1 - x(3))*x(4);
    gamma_pdf = @(a, r) r^a*sqrt(a/6.2832)/(1 + 1/(12*a)) * t.^(a - 1).*exp(a*(1 - r*t));
    p.name  = 'HS70';
    p.f     = @(x) sum((x(3)*gamma_pdf(x(2), r(x)) + (1 - x(3))*gamma_pdf(x(1), r(x)/x(4)) - y).^2);
    p.g     = @(x) r(x);
    p.g_min = 0;
    p.g_max = Inf;
    p.x_min = 1e-5*ones(4, 1);
    p.x_max = [100; 100; 1; 100];
    p.start = [2; 4; 0.04; 2];
    p.f_best = 0.00749846356;  % Schittkowski (2008)
end
