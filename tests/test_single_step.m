classdef test_single_step < matlab.unittest.TestCase
% test_single_step  Tests solver accuracy against a known solution (single solve, to convergence).
    properties (TestParameter)
        problem = {'p01', 'p02', 'p03', 'p04'}
    end

    properties (Constant)
        CostTol = 1e-4     % relative, 0.01%
        MaxIter = 100      % SQP iterations allowed to converge
    end

    methods (TestClassSetup)
        function add_paths(~)
            here = fileparts(mfilename('fullpath'));
            addpath(fileparts(here), fullfile(fileparts(here), 'qp'), fullfile(here, 'helpers'), fullfile(here, 'problems'))
        end
    end

    methods (Test)
        function matches_solution(test, problem)
            p = set_problem_defaults(feval(problem));
            cost = feval([problem '_sol']);
            nmpc = controller(p);
            nmpc.Optimisation.FirstStepSQPMaxIter = test.MaxIter;
            nmpc.Optimisation.HessianApproximation = p.hessian;
            nmpc.Optimisation.ComputeCost = true;
            guess = struct('X', p.x_guess, 'U', repmat(p.u_ref, 1, p.N));
            [~, info] = nmpc.step(p.x0, p.y_ref, 'InitialGuess', guess, 'InputReference', p.u_ref);
            test.verifyEqual(info.ExitFlag, 1, 'rtimpc did not converge')
            test.verifyEqual(info.Cost, cost, 'RelTol', test.CostTol)
        end
    end
end

function nmpc = controller(p)
    nx = numel(p.x0);
    nmpc = rtimpc(nx=nx, nu=numel(p.u_min), ny=size(p.C, 1));
    nmpc.Ts = p.Ts;
    nmpc.PredictionHorizon = p.N;
    nmpc.Model.StateFcn = p.dynamics;
    nmpc.Model.OutputFcn = @(x, u) p.C * x;
    nmpc.Jacobian.OutputFcn = @(x, u) p.C;
    nmpc.Weights.Qy = p.Qy;
    nmpc.Weights.Qyf = p.Qyf;
    nmpc.Weights.R = p.R;
    nmpc.Weights.InputLinear = p.r;
    nmpc.Constraints.InputMin = p.u_min;
    nmpc.Constraints.InputMax = p.u_max;
    nmpc.Constraints.StateMin = p.x_min;
    nmpc.Constraints.StatePenaltyL1 = Inf;
    if ~isempty(p.x_end)
        nmpc.Model.TerminalConstraintFcn = @(x) x - p.x_end;
        nmpc.Constraints.TerminalConstraintMin = zeros(nx, 1);
        nmpc.Constraints.TerminalConstraintMax = zeros(nx, 1);
        nmpc.Constraints.TerminalConstraintPenaltyL1 = Inf;
    end
end
