function run_bench(name, derivatives)
% run_bench                 Solves the problems in README.md with rtimpc, printing each result (takes a few minutes)
% run_bench hs              only the problems starting with 'hs'
% run_bench hs fd-central   with central finite differences, instead of exact derivatives from CasADi (casadi.org)
    arguments
        name = ''
        derivatives {mustBeMember(derivatives, {'casadi', 'fd-central'})} = 'casadi'
    end
    here = fileparts(mfilename('fullpath'));
    tests = fileparts(here);
    root = fileparts(tests);
    addpath(root, fullfile(root, 'qp'), fullfile(tests, 'helpers'), genpath(fullfile(tests, 'problems')))
    before = warning('off', 'MATLAB:illConditionedMatrix');  % from trial steps that are too long, which are then rejected
    restore = onCleanup(@() warning(before));
    hs_files = dir(fullfile(tests, 'problems', 'hock_schittkowski', '*.m'));
    hs_problems = erase({hs_files.name}, '.m');
    problems = [hs_problems, {'lit02', 'dompc02', 'dompc03'}];
    results = struct('group', {}, 'verdict', {}, 'row', {});
    for problem = problems(startsWith(problems, name))
        p = feval(problem{1});
        best = p.f_best;
        tol = 1e-6 * abs(best);
        if best == 0, tol = 1e-6; end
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
        for guess = guesses(:)'
            nmpc = controller(p);
            if strcmp(derivatives, 'casadi') && startsWith(problem{1}, 'hs'), use_exact_derivatives(nmpc, p), end
            nmpc.Optimisation.FirstStepSQPMaxIter = 200;
            nmpc.Optimisation.ComputeCost = true;
            [~, info] = nmpc.step(p.x0, p.y_ref, 'InitialGuess', guess{1});
            if info.ExitFlag ~= 1, verdict = 'did not converge';
            elseif abs(info.Cost - best) > tol, verdict = 'suboptimal';
            else, verdict = 'optimal';
            end
            row = sprintf('%s   %-17s cost %-12.7g best known %-12.7g %3d iterations', label, verdict, info.Cost, best, info.SQPIterations);
            fprintf('%s\n', row)
            results(end+1) = struct('group', group, 'verdict', verdict, 'row', row);
        end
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
