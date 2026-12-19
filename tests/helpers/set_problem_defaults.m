function p = set_problem_defaults(p)
    nx = numel(p.x0);  nu = numel(p.u_min);
    default.Qy      = zeros(nx);
    default.Qyf     = zeros(nx);
    default.R       = zeros(nu);
    default.u_ref   = zeros(nu, 1);
    default.r       = zeros(nu, 1);
    default.x_min   = -Inf(nx, 1);
    default.x_end   = [];
    default.hessian = 'gauss-newton';
    for f = fieldnames(default)'
        if ~isfield(p, f{1}), p.(f{1}) = default.(f{1}); end
    end
end
