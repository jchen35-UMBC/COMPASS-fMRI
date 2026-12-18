function tests = test_COMPASS_figure_provenance
%TEST_COMPASS_FIGURE_PROVENANCE Fast tests for curated figure inputs.
tests = functiontests(localfunctions);
end

function testCuratedAssetsMatchManifest(testCase)
audit = validate_COMPASS_figure_assets(ThrowOnFailure=false);
verifyTrue(testCase,all(audit.Exists));
verifyTrue(testCase,all(audit.BytesMatch));
verifyTrue(testCase,all(audit.HashMatch));
end

function testFigureRegistryHasUniqueSupportedRows(testCase)
paths = make_COMPASS_figure_paths();
registry = readtable(paths.ProvenanceManifest,"TextType","string", ...
    'VariableNamingRule','preserve');
verifyEqual(testCase,numel(unique(lower(registry.ManuscriptFile))), ...
    height(registry));
verifyEqual(testCase,height(registry),40);
worked = ["COMPASS_worked_example_IC42.png","COMPASS_worked_example_IC87.png"];
verifyTrue(testCase,all(ismember(worked,registry.ManuscriptFile)));
supported = ["MATLAB","MATLAB + curated assets", ...
    "curated source asset","editable design asset"];
verifyTrue(testCase,all(ismember(registry.GenerationClass,supported)));
verifyFalse(testCase,any(registry.ManuscriptFile == ""));
verifyFalse(testCase,any(registry.SourcePath == ""));
end
