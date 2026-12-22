function run_bench(name)
% run_bench      Solves the problems in README.md with rtimpc, printing each result (takes a few minutes)
% run_bench hs   only the problems starting with 'hs'
    if nargin < 1, name = ''; end
    here = fileparts(mfilename('fullpath'));
    tests = fileparts(here);
    root = fileparts(tests);
    addpath(root, fullfile(root, 'qp'), fullfile(tests, 'helpers'), genpath(fullfile(tests, 'problems')))
    before = warning('off', 'MATLAB:illConditionedMatrix');  % from trial steps that are too long, which are then rejected
    restore = onCleanup(@() warning(before));
    hs_files = dir(fullfile(tests, 'problems', 'hock_schittkowski', '*.m'));
    hs_problems = erase({hs_files.name}, '.m');
    problems = [hs_problems, {'lit02', 'dompc02', 'dompc03'}];
    for problem = problems(startsWith(problems, name))
        p = feval(problem{1});
        best = p.f_best;
        tol = 1e-6 * abs(best);
        if best == 0, tol = 1e-6; end
        fprintf('%s\n', p.name)
        if startsWith(problem{1}, 'hs')
            guesses = {struct('X', [p.start, p.start], 'U', p.start)};
            p = nlp_to_ocp(p);
        else
            guesses = p.guesses;
            p = set_problem_defaults(p);
        end
        for guess = guesses(:)'
            nmpc = controller(p);
            nmpc.Optimisation.FirstStepSQPMaxIter = 200;
            nmpc.Optimisation.ComputeCost = true;
            [~, info] = nmpc.step(p.x0, p.y_ref, 'InitialGuess', guess{1});
            if info.ExitFlag ~= 1, verdict = 'did not converge';
            elseif abs(info.Cost - best) > tol, verdict = 'suboptimal';
            else, verdict = 'optimal';
            end
            fprintf('    %-17s cost %-12.7g best known %-12.7g %3d iterations\n', verdict, info.Cost, best, info.SQPIterations)
        end
    end
end
