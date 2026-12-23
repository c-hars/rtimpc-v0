function run_bench(name, solver, derivatives)
% run_bench                        Solves the problems in README.md with rtimpc, printing each result (takes a few minutes)
% run_bench hs                     only the problems starting with 'hs'
% run_bench hs ipopt               with IPOPT, acados or fmincon
% run_bench hs rtimpc fd-central   with central finite differences, instead of exact derivatives from CasADi (casadi.org)
    arguments
        name = ''
        solver {mustBeMember(solver, {'rtimpc', 'ipopt', 'acados', 'fmincon'})} = 'rtimpc'
        derivatives {mustBeMember(derivatives, {'casadi', 'fd-central'})} = 'casadi'
    end
    if ~strcmp(solver, 'rtimpc') && ~strcmp(derivatives, 'casadi'), error('Only rtimpc can use fd-central.'), end
    here = fileparts(mfilename('fullpath'));
    tests = fileparts(here);
    root = fileparts(tests);
    addpath(root, fullfile(root, 'qp'), fullfile(tests, 'helpers'), genpath(fullfile(tests, 'problems')))
    before = warning('off', 'MATLAB:illConditionedMatrix');  % from trial steps that are too long, which are then rejected
    before(2) = warning('off', 'MATLAB:nearlySingularMatrix');  % from fmincon's own linear solves
    restore = onCleanup(@() warning(before));
    hs_files = dir(fullfile(tests, 'problems', 'hock_schittkowski', '*.m'));
    hs_problems = erase({hs_files.name}, '.m');
    problems = [hs_problems, {'lit02', 'dompc02', 'dompc03', 'grampc03', 'lit05', 'lit06'}];
    results = struct('group', {}, 'verdict', {}, 'row', {});
    for problem = problems(startsWith(problems, name))
        p = feval(problem{1});
        best = p.f_best;
        tol = 1e-5 * abs(best);
        if best == 0, tol = 1e-5; end
        if startsWith(problem{1}, 'hs')
            group = 'Hock-Schittkowski';
            label = sprintf('%-5s', p.name);
            guesses = {struct('X', [p.start, p.start], 'U', p.start)};
            p = nlp_to_ocp(p);
        else
            group = 'Others';
            label = sprintf('%-41s', p.name);
            guesses = p.guesses;
            p = set_problem_defaults(p);
        end
        if strcmp(solver, 'acados'), acados = acados_solver(p, 200); end
        for guess = guesses(:)'
            switch solver
                case 'rtimpc'
                    nmpc = controller(p);
                    if strcmp(derivatives, 'casadi'), use_exact_derivatives(nmpc, p), end
                    nmpc.Optimisation.FirstStepSQPMaxIter = 200;
                    nmpc.Optimisation.ComputeCost = true;
                    [~, info] = nmpc.step(p.x0, p.y_ref, 'InitialGuess', guess{1});
                    converged = info.ExitFlag == 1;
                    cost = info.Cost;
                    iterations = info.SQPIterations;
                case 'ipopt'
                    [cost, ~, ~, stats] = solve_ipopt(p, guess{1}, struct('max_iter', 200));
                    converged = stats.success;
                    iterations = stats.iter_count;
                case 'acados'
                    [cost, iterations, converged] = solve_acados(acados, guess{1});
                case 'fmincon'
                    [cost, iterations, converged] = solve_fmincon(p, guess{1}, 200);
            end
            if ~converged, verdict = 'did not converge';
            elseif abs(cost - best) > tol, verdict = 'suboptimal';
            else, verdict = 'optimal';
            end
            row = sprintf('%s   %-17s cost %-12.7g best known %-12.7g %3d iterations', label, verdict, cost, best, iterations);
            fprintf('%s\n', row)
            results(end+1) = struct('group', group, 'verdict', verdict, 'row', row);
        end
        if strcmp(solver, 'acados'), [~] = evalc('clear acados'); end  % otherwise prints 'delete template... done.'
    end

    for group = {'Hock-Schittkowski', 'Others'}
        in_group = results(strcmp({results.group}, group{1}));
        if isempty(in_group), continue, end
        verdicts = {in_group.verdict};
        optimal = strcmp(verdicts, 'optimal');
        fprintf('\n--- %s: %d/%d (%d optimal, %d suboptimal, %d did not converge) ---\n', group{1}, nnz(optimal), numel(optimal), ...
            nnz(optimal), nnz(strcmp(verdicts, 'suboptimal')), nnz(strcmp(verdicts, 'did not converge')))
        for miss = in_group(~optimal), fprintf('%s\n', miss.row), end
    end
end
