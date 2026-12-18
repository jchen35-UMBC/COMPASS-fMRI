function tests = test_COMPASS_configuration
%TEST_COMPASS_CONFIGURATION Fast tests that do not require study data.
tests = functiontests(localfunctions);
end

function testReferenceConfigurationIsValid(testCase)
config = make_COMPASS_reference_config();
verifyWarningFree(testCase, @() validate_COMPASS_config(config));
end

function testEnvironmentOverrides(testCase)
environment = make_COMPASS_environment(struct( ...
    'DataRoot', "D:\study", ...
    'OutputRoot', "D:\results", ...
    'GiftRoot', "D:\gift", ...
    'ClusterRoot', "/cluster/compass"));
verifyEqual(testCase, environment.DataRoot, "D:\study");
verifyEqual(testCase, environment.OutputRoot, "D:\results");
verifyEqual(testCase, environment.GiftRoot, "D:\gift");
verifyEqual(testCase, environment.ClusterRoot, "/cluster/compass");
verifyEqual(testCase, environment.NeuromarkNifti, ...
    fullfile("D:\study","Neuromark","neuromark_53.nii"));
verifyEqual(testCase, environment.NeuromarkMembership, ...
    fullfile("D:\gift","gift","GroupICAT","icatb", ...
    "icatb_templates","Neuromark_fMRI_1.0.txt"));
end

function testUnknownEnvironmentFieldIsRejected(testCase)
verifyError(testCase, ...
    @() make_COMPASS_environment(struct('UnknownPath',"x")), ...
    'COMPASS:InvalidEnvironment');
end

function testDatasetCatalogContainsManuscriptRuns(testCase)
environment = make_COMPASS_environment(struct('DataRoot',tempdir));
catalog = make_COMPASS_dataset_catalog(environment);
keys = string({catalog.ResultsPrefix});
expected = ["GSP_ERBM","GSP_InfoMax","HCP_ERBM","HCP_InfoMax", ...
    "BSNIP2_ERBM","BSNIP2_InfoMax"];
verifyEqual(testCase, keys, expected);
verifyEqual(testCase, [catalog.ExpectedNComponents], 100*ones(1,6));
end

function testAnalysisPathsFollowConfiguredRoot(testCase)
root = fullfile(string(tempdir),"compass-output");
paths = make_COMPASS_analysis_paths(root);
verifyEqual(testCase, paths.Root, root);
verifyEqual(testCase, paths.TemplateUtility, ...
    fullfile(root,"TemplateUtility"));
end

function testTemplateUtilityUsesConfiguredClusterRoot(testCase)
environment = make_COMPASS_environment(struct( ...
    'DataRoot', "D:\study", ...
    'OutputRoot', "D:\results", ...
    'GiftRoot', "D:\gift", ...
    'ClusterRoot', "/cluster/compass"));
config = make_COMPASS_template_utility_config(environment);

verifyEqual(testCase, config.Cluster.Root, "/cluster/compass");
verifyEqual(testCase, config.Cluster.BankDirectory, ...
    "/cluster/compass/TemplateBanks");
verifyEqual(testCase, config.Cluster.MaskFile, ...
    "/cluster/compass/Inputs/ALL_ERBMMask.nii");
end
