classdef test_multiple_steps < matlab.unittest.TestCase
% test_multiple_steps  Tests solver accuracy against a known solution (closed-loop run, RTI).
    properties (TestParameter)
        problem = {'acados09', 'dompc04', 'grampc01b'}
        iterations = struct('RTI', 1)
    end

    properties (Constant)
        CostTol = 1e-3  % relative, 0.1%
    end

    methods (TestClassSetup)
        function add_paths(~)
            here = fileparts(mfilename('fullpath'));
            addpath(fileparts(here), fullfile(fileparts(here), 'qp'), fullfile(here, 'helpers'), genpath(fullfile(here, 'problems')))
        end
    end

    methods (Test)
        function matches_solution(test, problem, iterations)
            p = set_problem_defaults(feval(problem));
            expected = feval([problem '_sol']);
            nmpc = controller(p);
            nmpc.Optimisation.SQPMaxIter = iterations;
            guess = {'InitialGuess', struct('X', p.x_guess, 'U', repmat(p.u_ref, 1, p.N))};
            x = p.x0;
            u_prev = p.u_prev;
            cost = 0;
            for k = 1:p.steps
                [y_ref, parameters] = get_horizon_data(p, k);
                [u, info] = nmpc.step(x, y_ref, 'InputReference', p.u_ref, 'InputPrevious', u_prev, 'Parameters', parameters, guess{:});
                test.assertGreaterThanOrEqual(info.ExitFlag, 0, 'rtimpc failed to solve a step')
                guess = {};  % from here on, start from the previous plan
                cost = cost + step_cost(p, k, x, u, u_prev);
                x = nmpc.simulate(x, u, parameters(:, 1:min(1, end)));
                u_prev = u;
            end
            test.verifyEqual(cost, expected, 'RelTol', test.CostTol, cost_message(cost, expected, test.CostTol))
        end
    end
end
