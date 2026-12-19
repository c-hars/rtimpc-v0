function p = set_problem_defaults(p)
    nx = numel(p.x0);  nu = numel(p.u_min);
    if ~isfield(p, 'C'), p.C = eye(nx); end  % outputs y = C x
    ny = size(p.C, 1);
    default.Qy      = zeros(ny);
    default.Qyf     = zeros(ny);
    default.R       = zeros(nu);
    default.y_ref   = zeros(ny, 1);
    default.u_ref   = zeros(nu, 1);
    default.r       = zeros(nu, 1);
    default.x_min   = -Inf(nx, 1);
    default.x_constr_penalty_L1 = Inf;  % penalty on breaking x_min (Inf: hard limit)
    default.x_constr_penalty_L2 = 0;
    default.x_end   = [];
    default.options = struct();  % solver settings, as in nmpc.Optimisation
    for f = fieldnames(default)'
        if ~isfield(p, f{1}), p.(f{1}) = default.(f{1}); end
    end
    if size(p.x_min, 2) == 1, p.x_min = repmat(p.x_min, 1, p.N); end
end
