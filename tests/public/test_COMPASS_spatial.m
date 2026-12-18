function tests = test_COMPASS_spatial
%TEST_COMPASS_SPATIAL Focused checks of connected-cluster morphology.
tests = functiontests(localfunctions);
end

function testSingleCoreMetricsAndSignInvariance(testCase)
dims = [9 9 9];
core = false(dims);
core(3:5,3:5,3:5) = true;

maps = zeros([dims 2]);
maps(:,:,:,1) = 5 * core;
maps(:,:,:,2) = -maps(:,:,:,1);

[~, tableOut] = evaluate_COMPASS_spatial(maps, true(dims));
tableOut = sortrows(tableOut, 'IC');

verifyEqual(testCase, tableOut.NumClusters, [1;1]);
verifyEqual(testCase, tableOut.LargestClusterMassFrac, ...
    [1;1], 'AbsTol', 1e-10);
verifyEqual(testCase, tableOut.EffectiveClusterCount, ...
    [1;1], 'AbsTol', 1e-10);
verifyEqual(testCase, tableOut.SpatialTier, [1;1]);
numericFields = {'TotalActivationSupport','ActiveVoxelCount', ...
    'LargestClusterMassFrac','Top2MassFrac', ...
    'ResidualMassFracAfterTop2','EffectiveClusterCount'};
for k = 1:numel(numericFields)
    verifyEqual(testCase, tableOut.(numericFields{k})(1), ...
        tableOut.(numericFields{k})(2), 'AbsTol', 1e-10);
end
end

function testTwentySixConnectivityJoinsDiagonalVoxels(testCase)
dims = [5 5 5];
volume = zeros(dims);
volume(2,2,2) = 5;
volume(3,3,3) = 5;

[~, tableOut] = evaluate_COMPASS_spatial( ...
    cat(4, volume, -volume), true(dims));
tableOut = sortrows(tableOut, 'IC');

verifyEqual(testCase, tableOut.ActiveVoxelCount(1), 2);
verifyEqual(testCase, tableOut.NumClusters(1), 1);
verifyEqual(testCase, tableOut.SpatialTier(1), 1);
end

function testEqualSeparatedFragmentsReachSevereTier(testCase)
dims = [11 11 11];
volume = zeros(dims);
locations = [ ...
    2 2 2; ...
    2 2 6; ...
    2 6 2; ...
    6 2 2; ...
    6 6 6; ...
    10 10 10];
for k = 1:size(locations,1)
    volume(locations(k,1),locations(k,2),locations(k,3)) = 5;
end

[~, tableOut] = evaluate_COMPASS_spatial( ...
    cat(4, volume, -volume), true(dims));
tableOut = sortrows(tableOut, 'IC');

verifyEqual(testCase, tableOut.NumClusters(1), 6);
verifyEqual(testCase, tableOut.EffectiveClusterCount(1), 6, 'AbsTol', 1e-10);
verifyEqual(testCase, tableOut.ResidualMassFracAfterTop2(1), 2/3, ...
    'AbsTol', 1e-10);
verifyTrue(testCase, tableOut.SevereDistributedFragmentConcern(1));
verifyEqual(testCase, tableOut.SpatialTier(1), 4);
end
