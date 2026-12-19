classdef test_hock_schittkowski < matlab.unittest.TestCase
% test_hock_schittkowski  Tests solver accuracy against known solutions (standard optimisation problems).
% Problems:  Hock & Schittkowski (1981), "Test examples for nonlinear programming codes"
% Solutions: CUTEst collection (bitbucket.org/optrove/sif)
    properties (TestParameter)
        problem = {'hs010', 'hs040', 'hs043', 'hs071', 'hs107', 'hs113'}
    end

    properties (Constant)
        CostTol = 1e-6
        MaxIter = 100
    end

    methods (TestClassSetup)
        function add_paths(~)
            here = fileparts(mfilename('fullpath'));
            addpath(fileparts(here), fullfile(fileparts(here), 'qp'), fullfile(here, 'helpers'), genpath(fullfile(here, 'problems')))
        end
    end

    methods (Test)
        function matches_published(test, problem)
            p = feval(problem);
            nmpc = controller(as_one_step(p));
            nmpc.Optimisation.FirstStepSQPMaxIter = test.MaxIter;
            nmpc.Optimisation.ComputeCost = true;
            guess = struct('X', [p.start, p.start], 'U', p.start);
            [~, info] = nmpc.step(p.start, zeros(size(p.start)), 'InitialGuess', guess);
            test.verifyEqual(info.ExitFlag, 1, 'rtimpc did not converge')
            test.verifyEqual(info.Cost, p.f_best, 'RelTol', test.CostTol, cost_message(info.Cost, p.f_best, test.CostTol))
        end
    end
end

function q = as_one_step(p)
% One step, where the next state is simply the input: the best input is the answer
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
