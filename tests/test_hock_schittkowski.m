classdef test_hock_schittkowski < matlab.unittest.TestCase
% test_hock_schittkowski  Tests solver accuracy against known solutions (standard optimisation problems).
% Problems:  Hock & Schittkowski (1981), "Test examples for nonlinear programming codes"
% Solutions: CUTEst collection (bitbucket.org/optrove/sif)
    properties (TestParameter)
        problem = {'hs010', 'hs040', 'hs043', 'hs071', 'hs107', 'hs113'}
    end

    properties (Constant)
        CostTol = 1e-5  % relative, 0.001%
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
            nmpc = controller(nlp_to_ocp(p));
            nmpc.Optimisation.FirstStepSQPMaxIter = test.MaxIter;
            nmpc.Optimisation.ComputeCost = true;
            guess = struct('X', [p.start, p.start], 'U', p.start);
            [~, info] = nmpc.step(p.start, zeros(size(p.start)), 'InitialGuess', guess);
            test.verifyEqual(info.ExitFlag, 1, 'rtimpc did not converge')
            test.verifyEqual(info.Cost, p.f_best, 'RelTol', test.CostTol, cost_message(info.Cost, p.f_best, test.CostTol))
        end
    end
end
