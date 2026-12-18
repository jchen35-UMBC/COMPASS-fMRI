function tests = test_COMPASS_temporal
%TEST_COMPASS_TEMPORAL Analytic feature and tier-aggregation checks.
tests = functiontests(localfunctions);
end

function testStandardizedFeaturesMatchDirectCalculation(testCase)
timeCourse = (1:40).';
[evaluation, tableOut] = evaluate_COMPASS_temporal(timeCourse, 1, 2.0);

z = (timeCourse - mean(timeCourse)) ./ std(timeCourse);
expectedExcessKurtosis = mean(z.^4) - 3;
expectedSpikeFraction = mean(abs(z) >= 3);

verifyEqual(testCase, evaluation.Features.TemporalMean, ...
    mean(timeCourse), 'AbsTol', 1e-12);
verifyEqual(testCase, evaluation.Features.TemporalStd, ...
    std(timeCourse), 'AbsTol', 1e-12);
verifyEqual(testCase, tableOut.TemporalExcessKurtosis, ...
    expectedExcessKurtosis, 'AbsTol', 1e-12);
verifyEqual(testCase, tableOut.SpikeFrac_Z3, ...
    expectedSpikeFraction, 'AbsTol', 1e-12);
end

function testConcernAggregationProducesFourTiers(testCase)
t = (0:39).';
timeCourse = sin(2*pi*t/13) + 0.1*cos(2*pi*t/7);

disabled = struct( ...
    'spike_frac_concern', 2, ...
    'spike_frac_z4_concern', 2, ...
    'spike_frac_severe', 2, ...
    'spike_frac_z4_severe', 2, ...
    'max_abs_z_severe', 1e6, ...
    'derivative_spike_frac_concern', 2, ...
    'derivative_spike_frac_severe', 2, ...
    'max_abs_derivative_z_severe', 1e6, ...
    'excess_kurtosis_concern', 1e6, ...
    'excess_kurtosis_severe', 1e6);

tier1 = temporal_tier(timeCourse, disabled);

oneConcern = disabled;
oneConcern.excess_kurtosis_concern = -1e6;
tier2 = temporal_tier(timeCourse, oneConcern);

twoConcerns = oneConcern;
twoConcerns.spike_frac_concern = -1e6;
tier3 = temporal_tier(timeCourse, twoConcerns);

severe = disabled;
severe.excess_kurtosis_severe = -1e6;
tier4 = temporal_tier(timeCourse, severe);

verifyEqual(testCase, [tier1 tier2 tier3 tier4], [1 2 3 4]);
end

function testTimeCourseOrientationDoesNotChangeFeatures(testCase)
t = (0:49).';
timeCourses = [sin(2*pi*t/17), cos(2*pi*t/11)];

[evaluationA, ~] = evaluate_COMPASS_temporal(timeCourses, 2, 2.0);
[evaluationB, ~] = evaluate_COMPASS_temporal(timeCourses.', 2, 2.0);

verifyEqual(testCase, evaluationA.Features{:,:}, ...
    evaluationB.Features{:,:}, 'AbsTol', 1e-12);
end

function tier = temporal_tier(timeCourse, override)
[~, tableOut] = evaluate_COMPASS_temporal(timeCourse, 1, 2.0, override);
tier = tableOut.TemporalTier;
end
