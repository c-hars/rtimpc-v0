function run_tests(name)
% run_tests           Runs all the tests, printing each result as it finishes.
% run_tests acados    only the problems from one source
% run_tests acados01  only one problem
    if nargin < 1, name = ''; end
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, 'helpers'), genpath(fullfile(here, 'problems')))
    suite = testsuite(here);
    problems = arrayfun(@(test) test.Parameterization(1).Name, suite, 'UniformOutput', false);
    [problems, order] = sort(problems);
    suite = suite(order);
    chosen = startsWith(problems, name);
    suite = suite(chosen);  problems = problems(chosen);
    if isempty(suite), error('run_tests:name', 'No problem starts with ''%s''.', name), end
    runner = matlab.unittest.TestRunner.withNoPlugins;
    runner.addPlugin(matlab.unittest.plugins.DiagnosticsRecordingPlugin)

    line = repmat('=', 1, 72);
    disp(line)
    passed = 0;  source = '';
    for k = 1:numel(suite)
        [new_source, number] = split_name(problems{k});
        if ~strcmp(new_source, source)
            if k > 1, fprintf('\n'), end
            source = new_source;
            fprintf('%s\n', source)
        end
        fprintf('  %-4s %-38s %-12s', number, title_of(problems{k}), kind_of(suite(k)))
        result = runner.run(suite(k));
        passed = passed + result.Passed;
        if result.Passed, verdict = 'PASS'; else, verdict = 'FAIL'; end
        fprintf('%s  %5.1f s\n', verdict, result.Duration)
        for record = result.Details.DiagnosticRecord, print_reason(record), end
    end
    disp(line)
    fprintf('tests: %2d | %d passed | %d failed\n', numel(suite), passed, numel(suite) - passed)
    if passed == numel(suite), disp('Status: SUCCESS!'), else, disp('Status: FAILURE!'), end
end

function [source, number] = split_name(problem)
    source = regexp(problem, '^[a-z]+', 'match', 'once');
    number = problem(numel(source)+1:end);
    titles = struct('dompc', 'do-mpc', 'grampc', 'GRAMPC', 'hs', 'Hock-Schittkowski', 'lit', 'Literature', 'matlab', 'MATLAB (MPC Toolbox)', 'matmpc', 'MATMPC', 'mpctools', 'MPCTools');
    if isfield(titles, source), source = titles.(source); end
end

function s = title_of(problem)
    try, p = feval(problem); s = p.name; catch, s = ''; end  % a broken problem fails in its test
end

function s = kind_of(test)
    if numel(test.Parameterization) > 1, s = test.Parameterization(2).Name; else, s = 'single step'; end
end

function print_reason(record)
    if strcmp(record.Event, 'ExceptionThrown'), reason = record.Exception.message;
    else, reason = record.TestDiagnosticResults.DiagnosticText;
    end
    fprintf('       %s\n', reason)
end
