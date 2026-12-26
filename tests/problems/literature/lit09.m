function p = lit09()
    p.name     = 'Orbit transfer, maximum radius';
    p.source   = 'Bryson & Ho (1975), "Applied Optimal Control", via YAPSS (orbit raising example)';
    p.dynamics = @lit09_dyn;
    p.N        = 100;
    p.Ts       = 3.32 / p.N;
    p.end_cost = @(x) -x(1);
    p.u_min    = -Inf;
    p.u_max    = Inf;
    p.end_constr = @(x) [x(3); x(4) - sqrt(1/x(1))];  % circular orbit at the end
    p.end_min  = [0; 0];
    p.end_max  = [0; 0];
    p.x0       = [1; 0; 0; 1; 1];
    s          = linspace(0, 1, p.N + 1);
    p.x_guess  = [1 + 0.5*s; pi*s; 0*s; 1 - 0.5*s; 1 - 0.0749*3.32*s];  % YAPSS's, and the mass
    p.options.HessianApproximation = 'exact';
    p.options.Regularise = 'project';
end
