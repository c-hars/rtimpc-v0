function p = grampc01a()
    p.name     = 'Quadrotor flying towards hover';
    p.source   = 'problem taken from GRAMPC (examples/Quadrotor)';
    p.dynamics = @grampc01_dyn;
    p.Ts       = 0.05;
    p.N        = 30;
    p.Qy       = p.Ts * eye(9);
    p.Qyf      = eye(9);
    p.R        = p.Ts * eye(4);
    p.u_min    = [0; -1; -1; -0.5];
    p.u_max    = [11; 1; 1; 0.5];
    p.u_ref    = [9.81; 0; 0; 0];  % hover
    p.x0       = [-3; 0; -3; 0; -3; 0; 0; 0; 0];
    p.x_guess  = p.x0 * linspace(1, 0, p.N + 1);  % straight line to the hover
end
