function tests = test_COMPASS_sensitivity
%TEST_COMPASS_SENSITIVITY Contracts for the prespecified policy variants.
tests = functiontests(localfunctions);
end

function testVariantCatalogMatchesPrespecifiedDesign(testCase)
variants = build_COMPASS_sensitivity_configurations();

verifyEqual(testCase, numel(variants), 15);
verifyEqual(testCase, numel(unique([variants.Name])), numel(variants));
verifyEqual(testCase, variants(1).Name, "reference");

fullNames = [variants([variants.ExecutionMode] == "full").Name];
verifyEqual(testCase, sort(fullNames), ...
    sort(["active_z_1p64", "active_z_2p33"]));
end

function testBundleDirectionsAndActiveSupportOverrides(testCase)
variants = build_COMPASS_sensitivity_configurations();

lenient = variants([variants.Name] == "lenient_bundle").Config;
strict = variants([variants.Name] == "strict_bundle").Config;
verifyLessThan(testCase, lenient.Priority.cortical_overlap_min, ...
    strict.Priority.cortical_overlap_min);
verifyLessThan(testCase, lenient.Domain.expandedMinDomainCoverage, ...
    strict.Domain.expandedMinDomainCoverage);
verifyGreaterThan(testCase, lenient.Tissue.artifact_dominance_thresh, ...
    strict.Tissue.artifact_dominance_thresh);
verifyGreaterThan(testCase, ...
    lenient.Priority.cortical_ventricle_max_exclusive, ...
    strict.Priority.cortical_ventricle_max_exclusive);

lowZ = variants([variants.Name] == "active_z_1p64").Config;
highZ = variants([variants.Name] == "active_z_2p33").Config;
verifyEqual(testCase, ...
    [lowZ.Tissue.z_thresh, lowZ.Spatial.z_thresh, lowZ.Anatomy.z_thresh], ...
    [1.64, 1.64, 1.64]);
verifyEqual(testCase, ...
    [highZ.Tissue.z_thresh, highZ.Spatial.z_thresh, highZ.Anatomy.z_thresh], ...
    [2.33, 2.33, 2.33]);
end
