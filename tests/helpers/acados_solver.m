function solver = acados_solver(p, max_iter)
% Builds an acados solver (docs.acados.org) for problem p, in a temporary folder
% Needs a C compiler, and acados's MATLAB interface and CasADi on the path
    p = set_problem_defaults(p);
    options = controller(p).Optimisation;
    if any([p.Qy(:); p.Qyf(:); p.r(:)]) || any(isfinite([p.rate_min; p.rate_max])) || ~isempty(options.IntervalLengths) || ~strcmp(options.Integrator, 'rk4')
        error('acados_solver only supports what the problems in bench/ use.')
    end
    nx = numel(p.x0);  nu = numel(p.u_min);  N = p.N;
    x = casadi.SX.sym('x', nx);
    u = casadi.SX.sym('u', nu);
    u_prev = casadi.SX.sym('u_prev', nu);  % an extra state, for the cost on changes in u

    if p.is_continuous_time, x_next = rk4(p.dynamics, x, u, p.Ts, options.IntegratorSubsteps);
    else, x_next = p.dynamics(x, u); end
    stage_cost = (u - p.u_ref)' * p.R * (u - p.u_ref) + (u - u_prev)' * p.R_rate * (u - u_prev);
    if ~isempty(p.stage_cost), stage_cost = stage_cost + p.stage_cost(x, u); end
    end_cost = casadi.SX(0);
    if ~isempty(p.end_cost), end_cost = p.end_cost(x); end

    ocp = AcadosOcp();
    [folder, name] = fileparts(tempname);
    folder = fullfile(folder, name);
    ocp.model.name = name(1:10);  % acados makes longer function names from it, MATLAB's limit is 63 characters
    ocp.model.x = [x; u_prev];
    ocp.model.u = u;
    ocp.model.disc_dyn_expr = [x_next; u];
    ocp.cost.cost_type_0 = 'EXTERNAL';
    ocp.cost.cost_type   = 'EXTERNAL';
    ocp.cost.cost_type_e = 'EXTERNAL';
    ocp.model.cost_expr_ext_cost_0 = stage_cost;
    ocp.model.cost_expr_ext_cost   = stage_cost;
    ocp.model.cost_expr_ext_cost_e = end_cost;

    c = ocp.constraints;
    c.x0 = [p.x0; zeros(nu, 1)];
    [c.idxbu, c.lbu, c.ubu] = bounds(p.u_min, p.u_max);
    [c.idxbx, c.lbx, c.ubx] = bounds(p.x_min(:, 1), p.x_max(:, 1));
    [c.idxbx_e, c.lbx_e, c.ubx_e] = bounds(p.x_min(:, end), p.x_max(:, end));
    if ~isempty(p.x_end), [c.idxbx_e, c.lbx_e, c.ubx_e] = bounds(p.x_end, p.x_end); end
    if ~isempty(p.path_constr)
        ocp.model.con_h_expr = p.path_constr(x, u);
        c.lh = finite(p.path_min);
        c.uh = finite(p.path_max);
        L1 = p.path_constr_penalty_L1 .* ones(size(p.path_min));
        L2 = p.path_constr_penalty_L2 .* ones(size(p.path_min));
        soft = find(isfinite(L1));
        if ~isempty(soft)
            c.idxsh = soft' - 1;
            ocp.cost.zl = L1(soft);      ocp.cost.zu = L1(soft);
            ocp.cost.Zl = 2 * L2(soft);  ocp.cost.Zu = 2 * L2(soft);  % acados halves these
        end
    end
    if ~isempty(p.start_constr)
        ocp.model.con_h_expr_0 = p.start_constr(x, u);
        c.lh_0 = finite(p.start_min);
        c.uh_0 = finite(p.start_max);
    end
    if ~isempty(p.end_constr)
        ocp.model.con_h_expr_e = p.end_constr(x);
        c.lh_e = finite(p.end_min);
        c.uh_e = finite(p.end_max);
    end

    regularise = struct('none', 'PROJECT', 'project', 'PROJECT', 'mirror', 'MIRROR');  % with none, acados's QPs fail on dompc03
    hessian = struct('exact', 'EXACT', 'gauss_newton', 'GAUSS_NEWTON');
    s = ocp.solver_options;
    s.N_horizon = N;
    s.tf = N * p.Ts;
    s.cost_scaling = ones(N + 1, 1);
    s.integrator_type = 'DISCRETE';
    s.hessian_approx = hessian.(strrep(options.HessianApproximation, '-', '_'));
    s.regularize_method = regularise.(options.Regularise);
    s.nlp_solver_type = 'SQP_WITH_FEASIBLE_QP';
    s.globalization = 'MERIT_BACKTRACKING';
    s.nlp_solver_max_iter = max_iter;

    ocp.code_gen_options.code_export_directory = fullfile(folder, 'c_generated_code');
    ocp.code_gen_options.json_file = fullfile(folder, 'ocp.json');
    mkdir(folder)
    back = cd(folder);
    restore = onCleanup(@() cd(back));
    [~] = evalc('solver = AcadosOcpSolver(ocp);');  % hides the build messages
end

function [index, lower, upper] = bounds(lower, upper)
    index = find(isfinite(lower) | isfinite(upper));
    lower = finite(lower(index));
    upper = finite(upper(index));
    index = index' - 1;
end

function limit = finite(limit)
    limit = min(max(limit, -1e10), 1e10);  % acados ignores limits from 1e10 up
end
