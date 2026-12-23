function p = rockit01()
    p.name     = 'Car following a path';
    p.source   = 'problem taken from rockit (examples/motion_planning_MPC.py), first step only';
    p.dynamics = @rockit01_dyn;
    p.is_continuous_time = false;
    p.Ts       = 1;
    p.N        = 10;
    p.C        = [1 0 0; 0 1 0];
    p.Qy       = eye(2);
    p.Qyf      = eye(2);
    p.u_min    = [-pi/6; 0; 0.05];
    p.u_max    = [pi/6; 1; 2];
    waypoints  = [5*sin(linspace(0, 2*pi, 31)); linspace(1, 2, 31).^2 * 10];
    p.x0       = [waypoints(:, 1); 0];
    p.y_ref    = waypoints(:, 1 + min(1:p.N, 6));  % the next 6 m of the path, then stay there
    p.u_ref    = [0; 0.5; 1];  % only the initial guess, as inputs cost nothing
    p.x_guess  = [p.x0, zeros(3, p.N)];
end
