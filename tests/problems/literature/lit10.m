function p = lit10()
    deg        = pi/180;
    p.name     = 'Boeing 727 windshear abort landing';
    p.source   = 'Bulirsch, Montrone & Pesch (1991), "Abort landing in the presence of windshear as a minimax optimal control problem", via Betts (2010)';
    p.N        = 160;
    p.Ts       = 40 / p.N;
    p.dynamics = @(x, u) lit10_dyn(x, u, p.Ts);
    p.is_continuous_time = false;
    p.end_cost = @(x) -x(7);
    p.u_min    = [-3*deg; -Inf];
    p.u_max    = [3*deg; Inf];
    p.x_max    = [Inf; Inf; Inf; Inf; 17.2*deg; Inf; Inf];
    p.path_constr = @(x, u) [u(2) - x(7)
                             x(2) - x(7)];
    p.path_min = [0; 0];
    p.path_max = [0; Inf];
    p.end_constr = @(x) [x(4); x(2) - x(7)];
    p.end_min  = [7.431*deg; 0];
    p.end_max  = [7.431*deg; Inf];
    p.x0       = [0; 0.6; 0.2397; -2.249*deg; 7.353*deg; 0; 0];
    s          = linspace(0, 1, p.N + 1);
    p.x_guess  = [9*s; 0.6 + 0.25*s; 0.2397 + 0*s; (-2.249 + (7.431 + 2.249)*s)*deg; 7.353*deg + 0*s; 40*s; 0*s];  % straight lines, as in ICLOCS toolbox's example
    p.options.HessianApproximation = 'exact';
end
