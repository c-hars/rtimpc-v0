function p = set_problem_defaults(p)
    nx = numel(p.x0);  nu = numel(p.u_min);
    if ~isfield(p, 'C'), p.C = eye(nx); end  % outputs y = C x
    ny = size(p.C, 1);
    default.is_continuous_time = true;  % true: dynamics give dx/dt and are integrated, false: dynamics are discrete and give the next state directly
    default.algebraic = [];  % g(x, z, u) = 0, which gives z in dynamics(x, z, u)
    default.Qy      = zeros(ny);
    default.Qyf     = zeros(ny);
    default.R       = zeros(nu);
    default.R_rate  = zeros(nu);
    default.stage_cost = [];  % @(x, u), on top of Qy and R
    default.end_cost   = [];  % @(x), on top of Qyf
    default.y_ref   = zeros(ny, 1);
    default.u_ref   = zeros(nu, 1);
    default.r       = zeros(nu, 1);
    default.u_prev  = zeros(nu, 1);
    default.rate_min = -Inf(nu, 1);  % limits on the change in u per step
    default.rate_max = Inf(nu, 1);
    default.x_min   = -Inf(nx, 1);
    default.x_max   = Inf(nx, 1);
    default.x_constr_penalty_L1 = Inf;  % penalty on breaking x_min, x_max (Inf: hard limits)
    default.x_constr_penalty_L2 = 0;
    default.path_constr = [];  % h(x, u), kept within path_min and path_max
    default.path_constr_penalty_L1 = Inf;
    default.path_constr_penalty_L2 = 0;
    default.start_constr = [];  % path_constr skips the first step, this covers it
    default.x_end   = [];
    default.end_constr = [];
    default.end_constr_penalty_L1 = Inf;
    default.end_constr_penalty_L2 = 0;
    default.parameters = [];
    default.options = struct();  % solver settings, as in nmpc.Optimisation
    for f = fieldnames(default)'
        if ~isfield(p, f{1}), p.(f{1}) = default.(f{1}); end
    end
    p.x_min = p.x_min .* ones(1, p.N);  % one column per step
    p.x_max = p.x_max .* ones(1, p.N);
end
