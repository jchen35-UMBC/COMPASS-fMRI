function tests = test_COMPASS_perturbations
%TEST_COMPASS_PERTURBATIONS Small contracts for controlled perturbations.
tests = functiontests(localfunctions);
end

function testTemporalDoseUsesFixedLocationsAndExpectedAmplitude(testCase)
config = make_COMPASS_perturbation_config();
spec = config.Temporal;
context = struct('RandomSeed', 17);
baseline = (-10:10)';

[atZero, zeroMetadata, state] = apply_COMPASS_perturbation( ...
    baseline, context, spec, 0, struct());
[perturbed, metadata] = apply_COMPASS_perturbation( ...
    baseline, context, spec, 2, state);

verifyEqual(testCase, atZero, baseline);
verifyEqual(testCase, zeroMetadata.ChangedData, "temporal");
expectedChange = zeros(size(baseline));
expectedChange(state.SpikeIndices) = ...
    2 * std(baseline) .* state.SpikeSigns;
verifyEqual(testCase, perturbed-baseline, expectedChange, 'AbsTol', 1e-12);
verifyEqual(testCase, metadata.SpikeIndices, state.SpikeIndices);
end

function testTissueRedistributionBalancesMassAndPreservesMapScale(testCase)
config = make_COMPASS_perturbation_config();
spec = config.Tissue;
baseline = zeros(3,3,3);
baseline(1,1,1) = 3;
baseline(1,1,2) = 2;
context = struct();
context.FuncMask = true(size(baseline));
context.SignalMask = false(size(baseline));
context.SignalMask(1,1,1:2) = true;
context.ArtifactMask = false(size(baseline));
context.RandomSeed = 23;

[atZero, ~, state] = apply_COMPASS_perturbation( ...
    baseline, context, spec, 0, struct());
[perturbed, metadata] = apply_COMPASS_perturbation( ...
    baseline, context, spec, 0.5, state);

verifyEqual(testCase, atZero, baseline);
verifyEqual(testCase, metadata.ChangedData, "tissue");
verifyEqual(testCase, metadata.RemovedSignalMass, ...
    metadata.AddedArtifactMass, 'AbsTol', 1e-12);
verifyEqual(testCase, metadata.RealizedSignalMassFraction, 0.5, ...
    'AbsTol', 1e-12);
verifyEqual(testCase, mean(perturbed(context.FuncMask)), ...
    mean(baseline(context.FuncMask)), 'AbsTol', 1e-12);
verifyEqual(testCase, centered_norm(perturbed, context.FuncMask), ...
    centered_norm(baseline, context.FuncMask), 'AbsTol', 1e-12);
end

function testSpatialRedistributionPreservesMeanAndCenteredEnergy(testCase)
config = make_COMPASS_perturbation_config();
spec = config.SpatialRedistribution;
baseline = zeros(5,5,5);
baseline(2,2,2) = 4;
baseline(2,2,3) = 3;
funcMask = true(size(baseline));
centered = baseline-mean(baseline(funcMask));

state = struct();
state.CoreMask = false(size(baseline));
state.CoreMask(2,2,2:3) = true;
state.CoreMap = zeros(size(baseline));
state.CoreMap(state.CoreMask) = centered(state.CoreMask);
state.Pattern = zeros(size(baseline));
state.Pattern(4,4,4) = 1;
state.Pattern(4,4,5) = -1;
state.EligibleMask = state.Pattern ~= 0;
state.CentersVoxel = [4 4 4; 4 4 5];
state.CentersWorldMM = state.CentersVoxel;
state.FragmentSigns = [1; -1];
context = struct('FuncMask', funcMask, 'RandomSeed', 31);

[atZero, ~] = apply_COMPASS_perturbation( ...
    baseline, context, spec, 0, state);
[perturbed, metadata] = apply_COMPASS_perturbation( ...
    baseline, context, spec, 1, state);

verifyEqual(testCase, atZero, baseline);
verifyNotEqual(testCase, perturbed, baseline);
verifyEqual(testCase, metadata.ChangedData, "spatial");
verifyEqual(testCase, metadata.RealizedRedistributionFraction, 1, ...
    'AbsTol', 1e-12);
verifyEqual(testCase, mean(perturbed(funcMask)), ...
    mean(baseline(funcMask)), 'AbsTol', 1e-12);
verifyEqual(testCase, centered_norm(perturbed, funcMask), ...
    centered_norm(baseline, funcMask), 'AbsTol', 1e-12);
end

function value = centered_norm(x, mask)
values = x(mask);
value = norm(values-mean(values), 2);
end
