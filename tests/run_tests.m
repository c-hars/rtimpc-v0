function run_tests()
% run_tests  Runs all the tests, printing each result as it finishes.
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, 'helpers'), fullfile(here, 'problems'))
    suite = testsuite(here);
    first = [suite.TestClass] == "test_single_step";
    suite = [suite(first), suite(~first)];
    runner = matlab.unittest.TestRunner.withNoPlugins;
    runner.addPlugin(matlab.unittest.plugins.DiagnosticsRecordingPlugin)

    line = repmat('=', 1, 60);
    disp(line)
    passed = 0;  category = "";
    for test = suite
        if test.TestClass ~= category
            if category ~= "", fprintf('\n'), end
            category = test.TestClass;
            fprintf('%s\n', heading(category))
        end
        fprintf('  %-45s', label(test))
        result = runner.run(test);
        passed = passed + result.Passed;
        if result.Passed, verdict = 'PASS'; else, verdict = 'FAIL'; end
        fprintf('%s  %6.1f s\n', verdict, result.Duration)
        for record = result.Details.DiagnosticRecord, print_reason(record), end
    end
    disp(line)
    fprintf('tests: %2d | %d passed | %d failed\n', numel(suite), passed, numel(suite) - passed)
    if passed == numel(suite), disp('Status: SUCCESS!'), else, disp('Status: FAILURE!'), end
end

function s = heading(category)
    s = char(strrep(erase(category, "test_"), "_", " "));
    s(1) = upper(s(1));
end

function s = label(test)
    values = {test.Parameterization.Name};
    try, p = feval(values{1}); name = p.name; catch, name = ''; end  % a broken problem fails in its test
    s = sprintf('%-5s %s', values{1}, name);
    if numel(values) > 1, s = sprintf('%s (%s)', s, values{2}); end
end

function print_reason(record)
    if strcmp(record.Event, 'ExceptionThrown'), reason = record.Exception.message;
    else, reason = record.TestDiagnosticResults.DiagnosticText;
    end
    fprintf('        %s\n', reason)
end
