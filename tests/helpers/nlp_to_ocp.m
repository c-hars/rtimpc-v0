function q = nlp_to_ocp(p)
% Poses a nonlinear program (NLP) as an optimal control problem (OCP) of one step, x_next = u
    q.dynamics = @(x, u) u;
    q.is_continuous_time = false;
    q.Ts = 1;
    q.N = 1;
    q.x0 = p.start;
    q.u_min = p.x_min;
    q.u_max = p.x_max;
    q.end_cost = p.f;
    q.end_constr = p.g;
    q.end_min = p.g_min;
    q.end_max = p.g_max;
    q.options.HessianApproximation = 'exact';
    q.options.Regularise = 'mirror';
    q = set_problem_defaults(q);
end
