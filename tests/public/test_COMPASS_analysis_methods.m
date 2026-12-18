function tests = test_COMPASS_analysis_methods
%TEST_COMPASS_ANALYSIS_METHODS Small checks of matching and domain unions.
tests = functiontests(localfunctions);
end

function testHungarianMatchingRecoversPermutationAndSign(testCase)
[x,y,z] = ndgrid(-1:1,-1:1,-1:1);
Adata = zeros(3,3,3,3);
Adata(:,:,:,1) = x;
Adata(:,:,:,2) = y;
Adata(:,:,:,3) = z;

Bdata = zeros(size(Adata));
Bdata(:,:,:,1) = -Adata(:,:,:,2);
Bdata(:,:,:,2) =  Adata(:,:,:,3);
Bdata(:,:,:,3) =  Adata(:,:,:,1);

A = matching_result("A", Adata);
B = matching_result("B", Bdata);
comparison = compare_COMPASS_spatial_reproducibility( ...
    A, B, struct('CommonMask', true(3,3,3), 'Verbose', false));

matches = sortrows(comparison.MatchTable, 'IC_A');
verifyEqual(testCase, matches.IC_B, [3;1;2]);
verifyEqual(testCase, matches.AbsSpatialCorr, ones(3,1), 'AbsTol', 1e-12);
verifyEqual(testCase, matches.SignedSpatialCorr, [1;-1;1], ...
    'AbsTol', 1e-12);
verifyTrue(testCase, all(matches.AcceptedMatch));
end

function testMergedDomainCoverageIsAUnion(testCase)
dims = [5 5 5];
maps = zeros([dims 2]);
maps(2,2,2,1) = 5;
maps(4,4,4,2) = 5;

R = struct();
R.ResultsPrefix = "synthetic";
R.ic_data = maps;
R.func_mask = true(dims);
R.ComponentPriorityTable = table((1:2).', 'VariableNames', {'IC'});
R.FunctionalDomainAssignment.LongTable = table( ...
    (1:2).', repmat("Visual",2,1), repmat("VI",2,1), true(2,1), ...
    'VariableNames', {'IC','Domain','Abbrev','Included'});

options = struct( ...
    'ZThreshold', 1, ...
    'DomainOrder', "Visual", ...
    'DomainAbbrev', "VI", ...
    'Verbose', false);
coverage = build_COMPASS_domain_coverage_maps(R, true(dims), options);

expected = false(dims);
expected(2,2,2) = true;
expected(4,4,4) = true;
verifyEqual(testCase, coverage.MergedSupport(:,:,:,1), expected);
verifyEqual(testCase, coverage.DomainTable.NumICsUsed, 2);
verifyEqual(testCase, coverage.DomainTable.ActiveVoxels, 2);
end

function R = matching_result(name, componentMaps)
R = struct();
R.ResultsPrefix = name;
R.ic_data = componentMaps;
R.func_mask = true(size(componentMaps,1),size(componentMaps,2), ...
    size(componentMaps,3));
R.ComponentPriorityTable = table((1:size(componentMaps,4)).', ...
    'VariableNames', {'IC'});
R.ComponentNiftiInfo = struct( ...
    'PixelDimensions', [1 1 1], ...
    'Transform', struct('T', eye(4)));
end
