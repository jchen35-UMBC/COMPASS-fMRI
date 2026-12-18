function tests = test_COMPASS_geometry
%TEST_COMPASS_GEOMETRY Synthetic checks of strict NIfTI-grid validation.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = tempname;
mkdir(root);
testCase.TestData.Root = root;

dims = [4 5 6];
componentFile = fullfile(root, 'components.nii');
maskFile = fullfile(root, 'mask.nii');
atlasFile = fullfile(root, 'atlas.nii');
niftiwrite(zeros([dims 2], 'single'), componentFile);
niftiwrite(ones(dims, 'uint8'), maskFile);
niftiwrite(ones(dims, 'single'), atlasFile);

testCase.TestData.ComponentFile = componentFile;
testCase.TestData.MaskFile = maskFile;
testCase.TestData.AtlasFile = atlasFile;
end

function teardownOnce(testCase)
root = testCase.TestData.Root;
if isfolder(root)
    rmdir(root, 's');
end
end

function testIdenticalComponentMaskAndAtlasGridsPass(testCase)
geometry = validate_COMPASS_geometry( ...
    testCase.TestData.ComponentFile, ...
    testCase.TestData.MaskFile, ...
    {testCase.TestData.AtlasFile}, true);

verifyTrue(testCase, geometry.FunctionalMaskComparison.AllMatch);
verifyEqual(testCase, numel(geometry.Atlases), 1);
verifyTrue(testCase, geometry.Atlases(1).Comparison.AllMatch);
verifyEqual(testCase, ...
    geometry.FunctionalMaskComparison.AffineMaxAbsDifference, 0);
verifyEqual(testCase, ...
    geometry.Atlases(1).Comparison.WorldBoundsMaxAbsDifference, 0);
end

function testStrictValidationRejectsDimensionMismatch(testCase)
badMask = fullfile(testCase.TestData.Root, 'bad_size_mask.nii');
niftiwrite(ones([5 5 6], 'uint8'), badMask);

verifyError(testCase, @() validate_COMPASS_geometry( ...
    testCase.TestData.ComponentFile, badMask, {}, true), ...
    'COMPASS:GeometryMismatch');
end

function testStrictValidationRejectsAffineMismatch(testCase)
badMask = fullfile(testCase.TestData.Root, 'bad_affine_mask.nii');
data = niftiread(testCase.TestData.MaskFile);
info = niftiinfo(testCase.TestData.MaskFile);
transform = double(info.Transform.T);
transform(4,1) = transform(4,1) + 5;
info.Transform = affine3d(transform);
info.TransformName = 'Sform';
info.raw.sform_code = int16(1);
info.raw.qform_code = int16(0);
info.raw.srow_x(4) = info.raw.srow_x(4) + 5;
niftiwrite(data, badMask, info);

writtenInfo = niftiinfo(badMask);
verifyGreaterThan(testCase, max(abs( ...
    double(writtenInfo.Transform.T(:))- ...
    double(niftiinfo(testCase.TestData.MaskFile).Transform.T(:)))), 0);
verifyError(testCase, @() validate_COMPASS_geometry( ...
    testCase.TestData.ComponentFile, badMask, {}, true), ...
    'COMPASS:GeometryMismatch');
end

function testNonStrictValidationReportsMismatch(testCase)
badMask = fullfile(testCase.TestData.Root, 'reported_bad_mask.nii');
niftiwrite(ones([5 5 6], 'uint8'), badMask);

testCase.applyFixture( ...
    matlab.unittest.fixtures.SuppressedWarningsFixture( ...
    'COMPASS:GeometryMismatch'));
geometry = validate_COMPASS_geometry( ...
    testCase.TestData.ComponentFile, badMask, {}, false);
verifyFalse(testCase, geometry.FunctionalMaskComparison.AllMatch);
verifyFalse(testCase, geometry.FunctionalMaskComparison.SizeMatches);
end
