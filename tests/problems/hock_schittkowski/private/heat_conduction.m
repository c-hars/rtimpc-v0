function p = heat_conduction(n)
% Time-optimal heat conduction with n variables, the solution is a series of 30 terms
    mu = pi*(0:29)' + 1;
    for k = 1:100, mu = pi*(0:29)' + atan(1./mu); end  % roots of mu*tan(mu) = 1
    A = 2*sin(mu)./(mu + sin(mu).*cos(mu));
    signs = [1; 2*(-1).^(1:n-1)'];
    rho = @(x) -(exp(-mu.^2*(triu(ones(n))*x.^2)')*signs + (-1)^n)./mu.^2;
    error_integral = @(rho) 2/15 + sum(A.*rho.*(mu.^3.*sin(mu).*rho - 2*(sin(mu)./mu - cos(mu))));

    p.f     = @(x) sum(x.^2);
    p.g     = @(x) error_integral(rho(x));
    p.g_min = -Inf;
    p.g_max = 1e-4;
    p.x_min = -Inf(n, 1);
    p.x_max = Inf(n, 1);
    p.start = 0.5*(-1).^(0:n-1)';
end
