classdef test_single_step < matlab.unittest.TestCase
% test_single_step  Tests solver accuracy against a known solution (single solve, to convergence).
    properties (TestParameter)
        problem = {'acados01', 'acados02', 'acados03', 'acados04', 'acados05', 'acados06a', 'acados06b', 'acados07', 'acados08', 'acados10', 'dompc01', 'grampc01a', 'grampc02', 'lit01', 'lit03', 'lit04', 'lit07', 'lit08', 'lit09', 'lit10', 'lit13', 'lit14', 'matlab01', 'matmpc01', 'mpctools02', 'rockit01'}
    end

    properties (Constant)
        CostTol = 1e-5     % relative, 0.001%
        MaxIter = 100      % SQP iterations allowed to converge
    end

    methods (TestClassSetup)
        function add_paths(~)
            here = fileparts(mfilename('fullpath'));
            addpath(fileparts(here), fullfile(fileparts(here), 'qp'), fullfile(here, 'helpers'), genpath(fullfile(here, 'problems')))
        end
    end

    methods (Test)
        function matches_solution(test, problem)
            p = set_problem_defaults(feval(problem));
            cost = feval([problem '_sol']);
            nmpc = controller(p);
            nmpc.Optimisation.FirstStepSQPMaxIter = test.MaxIter;
            nmpc.Optimisation.ComputeCost = true;
            guess = struct('X', p.x_guess, 'U', repmat(p.u_ref, 1, size(p.x_guess, 2) - 1));
            [~, info] = nmpc.step(p.x0, p.y_ref, 'InitialGuess', guess, 'InputReference', p.u_ref, 'InputPrevious', p.u_prev);
            test.verifyEqual(info.ExitFlag, 1, 'rtimpc did not converge')
            test.verifyEqual(info.Cost, cost, 'RelTol', test.CostTol, cost_message(info.Cost, cost, test.CostTol))
        end
    end
end
