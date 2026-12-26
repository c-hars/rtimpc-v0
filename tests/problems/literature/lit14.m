function p = lit14()
    p.name     = 'Catalyst mixing in a tubular reactor';
    p.source   = 'Dolan, More & Munson (2004), "Benchmarking optimization software with COPS 3.0", with RK4 instead of collocation';
    p.dynamics = @lit14_dyn;
    p.N        = 100;
    p.Ts       = 1 / p.N;
    p.end_cost = @(x) -1 + x(1) + x(2);
    p.u_min    = 0;
    p.u_max    = 1;
    p.x0       = [1; 0];
    p.x_guess  = repmat(p.x0, 1, p.N + 1);  % COPS's
    p.options.HessianApproximation = 'exact';
end
