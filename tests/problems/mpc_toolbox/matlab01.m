function p = matlab01()
    p.name     = 'Rocket landing with minimum fuel';
    p.source   = 'problem taken from MPC Toolbox (Landing a Vehicle Using Multistage Nonlinear MPC)';
    p.dynamics = @matlab01_dyn;
    p.Ts       = 0.2;
    p.N        = 50;
    p.r        = [1; 1];  % linear input cost: fuel
    p.u_min    = [0; 0];
    p.u_max    = [8; 8];
    p.x_min    = [-Inf; 10; -Inf; -Inf; -Inf; -Inf];  % stay above the pad
    p.x0       = [-30; 60; 0; 0; 0; 0];
    p.x_end    = [0; 10; 0; 0; 0; 0];  % landed, upright, at rest
    p.x_guess  = repmat(p.x0, 1, p.N + 1);
    p.options.HessianApproximation = 'exact';  % a fuel-only cost has no curvature of its own
end
