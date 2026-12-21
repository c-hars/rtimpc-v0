function p = matmpc01()
    p.name     = 'Tethered drone landing on a slope';
    p.source   = 'problem taken from MATMPC (examples/TethUAV)';
    p.dynamics = @matmpc01_dyn;
    p.Ts       = 0.01;
    p.N        = 30;
    p.stage_cost = @stage_cost;
    p.end_cost = @(x) 0.5 * (200*(x(1) + pi/6)^2 + x(2)^2 + 200*(x(3) - pi/6)^2);
    p.u_min    = [-Inf; -Inf; 0; 0];
    p.u_max    = Inf(4, 1);
    p.x_min    = [-Inf; -Inf; -Inf; -Inf; 0; -1.2];
    p.x_max    = [Inf; Inf; Inf; Inf; 15; 1.2];
    p.path_constr = @(x, u) [tension(x)
                              0.2*sin(x(3) - pi/6) - sin(pi/6 + x(1)) - u(3)   % propellers clear of the slope
                             -0.2*sin(x(3) - pi/6) - sin(pi/6 + x(1)) - u(4)];
    p.path_min = [0; -Inf; -Inf];
    p.path_max = [10; 0; 0];
    p.end_constr = @tension;
    p.end_min  = 0;
    p.end_max  = 10;
    p.x0       = [0; 0; 0; 0; 9.81; 0];  % hovering
    p.x_guess  = repmat(p.x0, 1, p.N + 1);
    p.options.IntegratorSubsteps = 2;
end

function J = stage_cost(x, u)
    slope_near = 1 / (1 + exp(-180/pi/3   * (-pi/6 + 16*pi/180 - x(1))));  % goes from 0 to 1 near the slope
    slope_nearer = 1 / (1 + exp(-180/pi/0.8 * (-pi/6 + 20*pi/180 - x(1))));
    J = 0.5 * (200*(x(1) + pi/6)^2 + x(2)^2 + 200*(x(3) - pi/6)^2 ...
             + 1e-4*u(1)^2 + 1e-4*u(2)^2 + 5000*u(3)^2 + 5000*u(4)^2 ...
             + (slope_near*(x(3) - pi/6))^2 + (slope_nearer*x(2))^2 + (slope_nearer*x(4))^2);
end

function T = tension(x)
    T = x(2)^2 - 9.81*sin(x(1)) + sin(x(1) + x(3)) * (x(5) + x(6));
end
