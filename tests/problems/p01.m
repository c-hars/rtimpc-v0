function p = p01()
    p.name     = 'Pendulum swing-up';
    p.source   = 'problem taken from acados (pendulum_on_cart_model)';
    p.dynamics = @p01_dyn;
    p.Ts       = 0.01;
    p.N        = 100;
    p.Qy       = diag([10, 10, 1e-4, 1e-4]);
    p.Qyf      = diag([1e3, 1e3, 1e-2, 1e-2]);
    p.R        = 1e-4;
    p.umin     = -80;
    p.umax     = 80;
    p.u_ref    = 0;
    p.x0       = [0; pi; 0; 0];
    p.x_guess  = p.x0 * linspace(1, 0, p.N + 1);  % straight line to upright
end
