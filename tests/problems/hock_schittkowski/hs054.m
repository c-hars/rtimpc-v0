function p = hs054()
% Normal distribution as the cost, unknowns from 1e-3 to 1e8
    mean = [1e4; 1; 2e6; 10; 1e-3; 1e8];
    sd = [8e3; 1; 7e6; 50; 0.05; 5e8];
    A = blkdiag([1, 0.2; 0.2, 1]/0.96, eye(4));
    z = @(x) (x - mean)./sd;
    p.name  = 'HS54';
    p.f     = @(x) -exp(-0.5*z(x)'*A*z(x));
    p.g     = @(x) x(1) + 4000*x(2);
    p.g_min = 17600;
    p.g_max = 17600;
    p.x_min = [0; -10; 0; 0; -1; 0];
    p.x_max = [2e4; 10; 1e7; 20; 1; 2e8];
    p.start = [6e3; 1.5; 4e6; 2; 3e-3; 5e7];
    p.f_best = -exp(-27/280);  % Schittkowski (2008)
end
