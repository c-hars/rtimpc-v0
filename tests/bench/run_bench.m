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
    problems = [hs_problems, {'lit02', 'dompc02', 'dompc03', 'grampc03', 'lit05', 'lit06', 'lit11', 'lit12', 'matlab02', 'mpctools01'}];
    results = struct('group', {}, 'verdict', {}, 'row', {});
    for problem = problems(startsWith(problems, name))
        p = feval(problem{1});
        if isfield(p, 'f_limit')  % for problems with many local solutions: any up to this cost counts
            lowest = -Inf;
            highest = p.f_limit;
            good = 'optimal enough';
            target = sprintf('limit %-17.7g', p.f_limit);
        else
            tol = 1e-5 * abs(p.f_best);
            if p.f_best == 0, tol = 1e-5; end
            lowest = p.f_best - tol;
            highest = p.f_best + tol;
            good = 'optimal';
            target = sprintf('best known %-12.7g', p.f_best);
        end
        if startsWith(problem{1}, 'hs')
            group = 'Hock-Schittkowski';
            label = p.name;
            guesses = {struct('X', [p.start, p.start], 'U', p.start)};
            p = nlp_to_ocp(p);
        else
            group = 'Others';
            label = [problem{1}, ' (', p.short_name, ')'];
            guesses = p.guesses;
            p = set_problem_defaults(p);
        end
        if strcmp(solver, 'acados') && strcmp(problem{1}, 'lit11')
            fprintf('%s   skipped: acados can''t build it yet (gcc runs out of memory)\n', label)
            continue
        end
        if strcmp(solver, 'acados'), acados = acados_solver(p, 200); end
        for i = 1:numel(guesses)
            guess = guesses{i};
            switch solver
                case 'rtimpc'
                    nmpc = controller(p);
                    if strcmp(derivatives, 'casadi'), use_exact_derivatives(nmpc, p), end
                    nmpc.Optimisation.FirstStepSQPMaxIter = 200;
                    nmpc.Optimisation.ComputeCost = true;
                    [~, info] = nmpc.step(p.x0, p.y_ref, 'InitialGuess', guess);
                    converged = info.ExitFlag == 1;
                    cost = info.Cost;
                    iterations = info.SQPIterations;
                case 'ipopt'
                    [cost, ~, ~, stats] = solve_ipopt(p, guess, struct('max_iter', 200));
                    converged = stats.success;
                    iterations = stats.iter_count;
                case 'acados'
                    [cost, iterations, converged] = solve_acados(acados, guess);
                case 'fmincon'
                    [cost, iterations, converged] = solve_fmincon(p, guess, 200);
            end
            if ~converged, verdict = 'did not converge';
            elseif cost < lowest || cost > highest, verdict = 'suboptimal';
            else, verdict = good;
            end
            run = '';
            if numel(guesses) > 1, run = sprintf(' %d/%d', i, numel(guesses)); end
            row = sprintf('%-32s   %-17s cost %-12.7g %s %3d iterations', [label, run], verdict, cost, target, iterations);
            fprintf('%s\n', row)
            results(end+1) = struct('group', group, 'verdict', verdict, 'row', row);
        end
        if strcmp(solver, 'acados'), [~] = evalc('clear acados'); end  % otherwise prints 'delete template... done.'
    end

    for group = {'Hock-Schittkowski', 'Others'}
        in_group = results(strcmp({results.group}, group{1}));
        if isempty(in_group), continue, end
        verdicts = {in_group.verdict};
        passed = ismember(verdicts, {'optimal', 'optimal enough'});
        fprintf('\n--- %s: %d/%d (%d suboptimal, %d did not converge) ---\n', group{1}, nnz(passed), numel(passed), ...
            nnz(strcmp(verdicts, 'suboptimal')), nnz(strcmp(verdicts, 'did not converge')))
        for miss = in_group(~passed), fprintf('%s\n', miss.row), end
    end
end
