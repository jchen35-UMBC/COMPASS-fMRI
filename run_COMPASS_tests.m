function results = run_COMPASS_tests()
%RUN_COMPASS_TESTS Run the fast, data-independent COMPASS test suite.

suiteRoot = string(fileparts(mfilename('fullpath')));
setup_COMPASS();
results = runtests(fullfile(suiteRoot,"tests","public"), ...
    'IncludeSubfolders', true);
disp(results);
if any([results.Failed])
    error('COMPASS:TestFailure', '%d COMPASS test(s) failed.', ...
        nnz([results.Failed]));
end
end
