function cost = run_ipopt(p)
% Cost of a run with IPOPT solving fully at every step
    p = set_problem_defaults(p);
    cost = 0;
    for k = 1:p.steps
        [~, X, U, stats] = solve_ipopt(p);
        if ~stats.success, warning('IPOPT did not solve step %d.', k), end
        cost = cost + step_cost(p, X(:, 1), U(:, 1), p.u_prev);
        p.x0 = X(:, 2);
        p.u_prev = U(:, 1);
        p.x_guess = X(:, [2:end, end]);
    end
end
