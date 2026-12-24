function nmpc = controller(p)
    nx = numel(p.x0);
    nmpc = rtimpc(nx=nx, nu=numel(p.u_min), ny=size(p.C, 1));
    nmpc.Ts = p.Ts;
    nmpc.PredictionHorizon = p.N;
    nmpc.Model.StateFcn = p.dynamics;
    if ~isempty(p.algebraic), [nmpc.Model.StateFcn, nmpc.Jacobian.StateFcn] = rtimpc.dae_reduce(p.dynamics, p.algebraic, p.z_guess); end
    nmpc.Model.IsContinuousTime = p.is_continuous_time;
    nmpc.Model.OutputFcn = @(x, u) p.C * x;
    nmpc.Jacobian.OutputFcn = @(x, u) p.C;
    nmpc.Weights.Qy = p.Qy;
    nmpc.Weights.Qyf = p.Qyf;
    nmpc.Weights.R = p.R;
    nmpc.Weights.InputLinear = p.r;
    if any(p.R_rate(:)), nmpc.Weights.RateR = p.R_rate; end
    if ~isempty(p.stage_cost), nmpc.Weights.StageCostFcn = @(x, u, ref) p.stage_cost(x, u); end
    if ~isempty(p.end_cost), nmpc.Weights.TerminalCostFcn = @(x, u, ref) p.end_cost(x); end
    nmpc.Constraints.InputMin = p.u_min;
    nmpc.Constraints.InputMax = p.u_max;
    nmpc.Constraints.RateMin = p.rate_min;
    nmpc.Constraints.RateMax = p.rate_max;
    nmpc.Constraints.StateMin = p.x_min;
    nmpc.Constraints.StateMax = p.x_max;
    nmpc.Constraints.StatePenaltyL1 = p.x_constr_penalty_L1;
    nmpc.Constraints.StatePenaltyL2 = p.x_constr_penalty_L2;
    for f = fieldnames(p.options)'
        nmpc.Optimisation.(f{1}) = p.options.(f{1});
    end
    if ~isempty(p.path_constr)
        nmpc.Model.PathConstraintFcn = p.path_constr;
        nmpc.Constraints.PathConstraintMin = p.path_min;
        nmpc.Constraints.PathConstraintMax = p.path_max;
        nmpc.Constraints.PathConstraintPenaltyL1 = p.path_constr_penalty_L1;
        nmpc.Constraints.PathConstraintPenaltyL2 = p.path_constr_penalty_L2;
    end
    if ~isempty(p.start_constr)
        nmpc.Model.InitialConstraintFcn = p.start_constr;
        nmpc.Constraints.InitialConstraintMin = p.start_min;
        nmpc.Constraints.InitialConstraintMax = p.start_max;
        nmpc.Constraints.InitialConstraintPenaltyL1 = Inf;
    end
    if ~isempty(p.x_end)
        nmpc.Model.TerminalConstraintFcn = @(x) x - p.x_end;
        nmpc.Constraints.TerminalConstraintMin = zeros(nx, 1);
        nmpc.Constraints.TerminalConstraintMax = zeros(nx, 1);
        nmpc.Constraints.TerminalConstraintPenaltyL1 = Inf;
    end
    if ~isempty(p.end_constr)
        nmpc.Model.TerminalConstraintFcn = p.end_constr;
        nmpc.Constraints.TerminalConstraintMin = p.end_min;
        nmpc.Constraints.TerminalConstraintMax = p.end_max;
        nmpc.Constraints.TerminalConstraintPenaltyL1 = p.end_constr_penalty_L1;
        nmpc.Constraints.TerminalConstraintPenaltyL2 = p.end_constr_penalty_L2;
    end
end
