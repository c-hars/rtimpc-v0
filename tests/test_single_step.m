classdef test_single_step < matlab.unittest.TestCase
% test_single_step  Tests solver accuracy against a known solution (single solve, to convergence).
    properties (TestParameter)
        problem = {'p01', 'p02'}
    end

    properties (Constant)
        CostTol = 1e-4     % relative, 0.01%
        MaxIter = 100      % SQP iterations allowed to converge
    end

    methods (TestClassSetup)
        function add_paths(~)
            here = fileparts(mfilename('fullpath'));
            addpath(fileparts(here), fullfile(fileparts(here), 'qp'), here, fullfile(here, 'problems'))
        end
    end

    methods (Test)
        function matches_solution(test, problem)
            p = feval(problem);
            cost = feval([problem '_sol']);
            nmpc = controller(p);
            nmpc.Optimisation.FirstStepSQPMaxIter = test.MaxIter;
            nmpc.Optimisation.ComputeCost = true;
            guess = struct('X', p.x_guess, 'U', repmat(p.u_ref, 1, p.N));
            [~, info] = nmpc.step(p.x0, zeros(nmpc.ny, 1), 'InitialGuess', guess, 'InputReference', p.u_ref);
            test.verifyEqual(info.ExitFlag, 1, 'rtimpc did not converge')
            test.verifyEqual(info.Cost, cost, 'RelTol', test.CostTol)
        end
    end
end

function nmpc = controller(p)
    nx = size(p.Qy, 1);
    nmpc = rtimpc(nx=nx, nu=size(p.R, 1), ny=nx);
    nmpc.Ts = p.Ts;
    nmpc.PredictionHorizon = p.N;
    nmpc.Model.StateFcn = p.dynamics;
    nmpc.Weights.Qy = p.Qy;
    nmpc.Weights.Qyf = p.Qyf;
    nmpc.Weights.R = p.R;
    nmpc.Constraints.InputMin = p.umin;
    nmpc.Constraints.InputMax = p.umax;
end
