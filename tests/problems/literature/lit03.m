function p = lit03()
    p.name     = 'Primbs 2D oscillator';
    p.source   = 'Primbs, Nevistic & Doyle (2000), "A receding horizon generalization of pointwise min-norm controllers"';
    p.dynamics = @lit03_dyn;
    p.Ts       = 0.01;
    p.N        = 500;
    p.end_cost = @(x) x(3) + lit03_cost_to_go(x);
    p.u_min    = -Inf;
    p.u_max    = Inf;
    p.x0       = [3; -2; 0];
    p.x_guess  = p.x0 * linspace(1, 0, p.N + 1);  % straight line to the origin
    p.options.HessianApproximation = 'exact';
    p.options.Regularise = 'project';
end
