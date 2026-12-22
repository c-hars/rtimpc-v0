function [cost, iterations, converged] = solve_acados(solver, guess)
    u_prev = [zeros(size(guess.U, 1), 1), guess.U];
    solver.reset();
    solver.set('init_x', [guess.X; u_prev]);
    solver.set('init_u', guess.U);
    [~] = evalc('solver.solve();');
    cost = solver.get_cost();
    iterations = solver.get('sqp_iter');
    converged = solver.get('status') == 0;
end
