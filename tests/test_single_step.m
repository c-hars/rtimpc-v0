classdef test_single_step < matlab.unittest.TestCase
% Solver accuracy, single step
    properties (TestParameter)
        problem = {'p01'}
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
            nmpc.Optimisation.FirstStepSQPMaxIter = 100;
            nmpc.Optimisation.ComputeCost = true;
            guess = struct('X', p.x_guess, 'U', zeros(nmpc.nu, p.N));
            [~, info] = nmpc.step(p.x0, zeros(nmpc.ny, 1), 'InitialGuess', guess);
            test.verifyEqual(info.Cost, cost, 'RelTol', 1e-4)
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
