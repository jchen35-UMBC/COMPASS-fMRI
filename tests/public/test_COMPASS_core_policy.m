function tests = test_COMPASS_core_policy
%TEST_COMPASS_CORE_POLICY Data-independent tests for policy integration.
tests = functiontests(localfunctions);
end

function testSpatialEvaluatorUsesReferencePolicy(testCase)
reference = make_COMPASS_reference_config();
[componentMaps, functionalMask] = synthetic_spatial_input();

[evaluation, ~] = evaluate_COMPASS_spatial(componentMaps, functionalMask);
verifyEqual(testCase, evaluation.Config, reference.Spatial);
end

function testTemporalEvaluatorUsesReferencePolicy(testCase)
reference = make_COMPASS_reference_config();
t = (0:79).';
timeCourses = [sin(2*pi*t/30), cos(2*pi*t/23)];

[evaluation, ~] = evaluate_COMPASS_temporal(timeCourses, 2, 2.0);
actual = rmfield(evaluation.Config, {'TR','use_TR_dependent_features'});

verifyEqual(testCase, actual, reference.Temporal);
verifyEqual(testCase, evaluation.Config.TR, 2.0);
verifyTrue(testCase, evaluation.Config.use_TR_dependent_features);
end

function testUnknownEvaluatorOverrideIsRejected(testCase)
[componentMaps, functionalMask] = synthetic_spatial_input();
verifyError(testCase, ...
    @() evaluate_COMPASS_spatial(componentMaps, functionalMask, ...
        struct('misspelled_threshold', 1)), ...
    'COMPASS:UnknownConfigField');
end

function testPriorityClassesCoverDocumentedOutcomes(testCase)
IC = (1:5).';
T_tissue = table(IC, [1;3;1;1;4], ...
    'VariableNames', {'IC','TissueTier'});
T_spatial = table(IC, ones(5,1), ...
    'VariableNames', {'IC','SpatialTier'});
T_temporal = table(IC, [4;3;1;4;1], ...
    'VariableNames', {'IC','TemporalTier'});

CortexEnergyFrac = [0.50;0.50;0.10;0.10;0.50];
CortexActivationFrac = CortexEnergyFrac;
SubcorticalGrayEnergyFrac = [0;0;0;0.50;0];
CerebellumEnergyFrac = zeros(5,1);
BrainstemEnergyFrac = zeros(5,1);
VentricleEnergyFrac = zeros(5,1);
WhiteMatterEnergyFrac = zeros(5,1);
Yeo7CoverageEnergyFrac = [0.30;0.30;0;0;0.30];
Yeo7CoverageActivationFrac = Yeo7CoverageEnergyFrac;

T_anatomy = table(IC, CortexEnergyFrac, CortexActivationFrac, ...
    SubcorticalGrayEnergyFrac, CerebellumEnergyFrac, ...
    BrainstemEnergyFrac, VentricleEnergyFrac, WhiteMatterEnergyFrac, ...
    Yeo7CoverageEnergyFrac, Yeo7CoverageActivationFrac);

[~, result] = classify_COMPASS_components( ...
    T_tissue, T_spatial, T_temporal, T_anatomy);

result = sortrows(result, 'IC');
actual = extractBefore(string(result.PriorityClass), ':');
verifyEqual(testCase, actual, ["A";"B";"C";"D";"E"]);
verifyEqual(testCase,result.TemporalTier,[4;3;1;4;1]);
verifyEqual(testCase, string(result.CandidateTrack(4)), "subcortical");
end

function testMildConcernLimitSeparatesClassBFromClassC(testCase)
IC = (1:2).';
T_tissue = table(IC, [3;3], 'VariableNames', {'IC','TissueTier'});
T_spatial = table(IC, [1;1], 'VariableNames', {'IC','SpatialTier'});
T_temporal = table(IC, [1;1], 'VariableNames', {'IC','TemporalTier'});

CortexEnergyFrac = [0.50;0.50];
CortexActivationFrac = CortexEnergyFrac;
Yeo7CoverageEnergyFrac = [0.30;0.30];
Yeo7CoverageActivationFrac = Yeo7CoverageEnergyFrac;
WhiteMatterEnergyFrac = [0;0.30];
StrongLateralityFlag = [true;true];
T_anatomy = table(IC, CortexEnergyFrac, CortexActivationFrac, ...
    Yeo7CoverageEnergyFrac, Yeo7CoverageActivationFrac, ...
    WhiteMatterEnergyFrac, StrongLateralityFlag);

[~, result] = classify_COMPASS_components( ...
    T_tissue, T_spatial, T_temporal, T_anatomy);
result = sortrows(result, 'IC');

verifyEqual(testCase, result.MildConcernCount, [2;3]);
verifyEqual(testCase, extractBefore(string(result.PriorityClass), ':'), ...
    ["B";"C"]);
end

function testSevereTierOverridesSpecialDomainCandidacy(testCase)
IC = 1;
T_tissue = table(IC, 4, 'VariableNames', {'IC','TissueTier'});
T_spatial = table(IC, 1, 'VariableNames', {'IC','SpatialTier'});
T_temporal = table(IC, 1, 'VariableNames', {'IC','TemporalTier'});
SubcorticalGrayEnergyFrac = 0.50;
T_anatomy = table(IC, SubcorticalGrayEnergyFrac);

[~, result] = classify_COMPASS_components( ...
    T_tissue, T_spatial, T_temporal, T_anatomy);

verifyEqual(testCase, extractBefore(string(result.PriorityClass), ':'), "E");
verifyEqual(testCase, string(result.CandidateTrack), "artifact/review");
end

function [componentMaps, functionalMask] = synthetic_spatial_input()
componentMaps = zeros(7,7,7,2);
componentMaps(3:5,3:5,3:5,1) = 1;
componentMaps(2:4,2:4,2:4,2) = -1;
functionalMask = true(7,7,7);
end
