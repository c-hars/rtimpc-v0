function p = acados04()
    p.name     = 'Unicycle robot driving to a point';
    p.source   = 'problem taken from acados (examples/acados_python/unicycle)';
    p.dynamics = @acados04_dyn;
    p.Ts       = 0.04;
    p.N        = 50;
    p.Qy       = p.Ts * diag([1e3, 1e3, 1e-4, 1e-3, 1e-3]);
    p.Qyf      = diag([1e3, 1e3, 1e-4, 1e-3, 1e-3]);
    p.R        = p.Ts * diag([0.5, 0.05]);
    p.u_min    = [-10; -Inf];
    p.u_max    = [10; Inf];
    p.x0       = [0; 0; 0; 0; 0];
    p.y_ref    = [1; 1; 0; 0; 0];  % 45 degrees off to the side
    p.x_guess  = zeros(5, p.N + 1);
    p.options.Integrator = 'irk';
end
