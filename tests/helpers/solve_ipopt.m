function [cost, X, U, stats] = solve_ipopt(p, guess, settings)
% Needs CasADi on the path (casadi.org)
    if nargin < 2, guess = []; end
    if nargin < 3, settings.tol = 1e-10; end
    [opti, X, U] = casadi_problem(p, guess);
    settings.print_level = 0;
    settings.sb = 'yes';  % "suppress banner"
    settings.bound_relax_factor = 0;
    opti.solver('ipopt', struct('print_time', false, 'detect_simple_bounds', true, 'show_eval_warnings', false), settings)
    try
        opti.solve();
    catch e
        if nargout < 4, rethrow(e), end  % otherwise stats says that it failed
    end
    stats = opti.stats();
    cost = opti.debug.value(opti.f);
    X = opti.debug.value(X);
    U = reshape(opti.debug.value(U), size(U));
end
