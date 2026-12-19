function p = acados07()
    p.name     = 'Furuta pendulum swing-up';
    p.source   = 'acados (examples/acados_python/furuta_pendulum), with later intervals of 0.05 s, not 0.046 s';
    p.dynamics = @acados07_dyn;
    p.Ts       = 0.025;
    p.N        = 15;
    p.options.IntervalLengths = [1, 2, 2, 2, 2, 2, 2, 2];  % in steps of Ts: 0.025 s, then 0.05 s
    p.options.IntegratorSubsteps = 2;
    p.Qy       = p.Ts/2 * diag([50, 500, 1, 1]);
    p.Qyf      = 1/2 * diag([50, 500, 1, 1]);
    p.R        = p.Ts/2 * 1e3;
    p.u_min    = -0.45;
    p.u_max    = 0.45;
    p.x0       = [0; pi; 0; 0];  % hanging down
    p.x_guess  = repmat(p.x0, 1, 9);
end
