function tests = test_COMPASS_anatomy
%TEST_COMPASS_ANATOMY Small atlas fixtures for localization and laterality.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = tempname;
mkdir(root);
dims = [9 9 9];

rightCortex = false(dims);
rightCortex(9,:,:) = true;
leftVentricle = false(dims);
leftVentricle(1,:,:) = true;

write_anatomy_fixture(root, rightCortex, leftVentricle);

testCase.TestData.AtlasDirectory = root;
testCase.TestData.VolumeSize = dims;
testCase.TestData.RightCortex = rightCortex;
testCase.TestData.LeftVentricle = leftVentricle;
testCase.TestData.Affine = [ ...
    6 0 0 -24; ...
    0 6 0   0; ...
    0 0 6   0; ...
    0 0 0   1];
end

function teardownOnce(testCase)
root = testCase.TestData.AtlasDirectory;
if isfolder(root)
    rmdir(root, 's');
end
end

function testCorticalLocalizationAndLaterality(testCase)
dims = testCase.TestData.VolumeSize;
volume = 5 * double(testCase.TestData.RightCortex);

[~, tableOut] = evaluate_COMPASS_anatomy( ...
    cat(4, volume, -volume), true(dims), ...
    testCase.TestData.AtlasDirectory, [], testCase.TestData.Affine);
tableOut = sortrows(tableOut, 'IC');

verifyEqual(testCase, tableOut.CortexActivationFrac(1), 1, 'AbsTol', 1e-12);
verifyEqual(testCase, tableOut.CortexEnergyFrac(1), 1, 'AbsTol', 1e-6);
verifyEqual(testCase, tableOut.LateralityIndexEnergy(1), 1, 'AbsTol', 1e-6);
verifyTrue(testCase, tableOut.StrongLateralityFlag(1));
verifyEqual(testCase, tableOut.DominantAnatomicalRegion(1), "Cortex");
verifyEqual(testCase, tableOut.AnatomicalProfile(1), "cortical-dominant");
end

function testVentricleFlagPrecedesGeneralProfiles(testCase)
dims = testCase.TestData.VolumeSize;
volume = 5 * double(testCase.TestData.LeftVentricle);

[~, tableOut] = evaluate_COMPASS_anatomy( ...
    cat(4, volume, -volume), true(dims), ...
    testCase.TestData.AtlasDirectory, [], testCase.TestData.Affine);
tableOut = sortrows(tableOut, 'IC');

verifyEqual(testCase, tableOut.VentricleActivationFrac(1), 1, 'AbsTol', 1e-12);
verifyEqual(testCase, tableOut.LateralityIndexEnergy(1), -1, 'AbsTol', 1e-6);
verifyTrue(testCase, tableOut.VentricleAdjacentFlag(1));
verifyTrue(testCase, tableOut.AnatomicalReviewFlag(1));
verifyEqual(testCase, tableOut.AnatomicalProfile(1), "ventricle-adjacent review");
end

function testSevenFunctionalDomainsAreBuiltFromIntendedAtlasSources(testCase)
root = tempname;
mkdir(root);
cleanup = onCleanup(@() rmdir(root, 's'));
dims = [7 7 7];
markers = [ ...
    2 2 2; ... % Subcortical: Harvard--Oxford thalamus
    2 2 4; ... % Auditory: Harvard--Oxford Heschl's gyrus
    2 4 2; ... % Sensorimotor: Yeo Somatomotor
    2 4 4; ... % Visual: Yeo Visual
    4 2 2; ... % Cognitive Control: Yeo Frontoparietal / Control
    4 2 4; ... % Default Mode: Yeo Default Mode
    4 4 2];    % Cerebellar: cerebellum probability atlas

write_domain_fixture(root, dims, markers);
maps = zeros([dims 7]);
for k = 1:7
    maps(markers(k,1), markers(k,2), markers(k,3), k) = 10;
end

[evaluation, tableOut] = evaluate_COMPASS_anatomy( ...
    maps, true(dims), root, [], eye(4));
tableOut = sortrows(tableOut, 'IC');

expectedLabels = ["Subcortical";"Auditory";"Sensorimotor"; ...
    "Visual";"Cognitive Control";"Default Mode";"Cerebellar"];
expectedDiagonal = [0.6 0.8 1 1 1 1 0.75];
activation = evaluation.AllenDomains.ActivationFracTotal;

verifyEqual(testCase, evaluation.AllenDomains.Labels, expectedLabels);
verifyEqual(testCase, tableOut.DominantAllenDomain_Energy, expectedLabels);
verifyEqual(testCase, diag(activation)', expectedDiagonal, 'AbsTol', 1e-6);
offDiagonal = activation-diag(diag(activation));
verifyEqual(testCase, offDiagonal, zeros(7), 'AbsTol', 1e-12);
verifyEqual(testCase, evaluation.AllenDomains.EnergyFracTotal, ...
    activation, 'AbsTol', 1e-6);
clear cleanup;
end

function testManualAndHeaderAffinesProduceIdenticalCoordinates(testCase)
dims = testCase.TestData.VolumeSize;
volume = zeros(dims);
volume(1,1,1) = 10;
volume(5,5,5) = 8;
volume(9,9,9) = 6;
maps = cat(4, volume, -volume);
manualAffine = testCase.TestData.Affine;
headerInfo = struct();
headerInfo.Transform = affine3d(manualAffine');

[manualEvaluation, manualTable] = evaluate_COMPASS_anatomy( ...
    maps, true(dims), testCase.TestData.AtlasDirectory, [], manualAffine);
[headerEvaluation, headerTable] = evaluate_COMPASS_anatomy( ...
    maps, true(dims), testCase.TestData.AtlasDirectory, headerInfo, []);
manualTable = sortrows(manualTable, 'IC');
headerTable = sortrows(headerTable, 'IC');

coordinateFields = { ...
    'PosteriorFossaActivationFrac','PosteriorFossaEnergyFrac', ...
    'InferiorActivationFrac','InferiorEnergyFrac', ...
    'DeepInferiorActivationFrac','DeepInferiorEnergyFrac', ...
    'BrainstemCoordActivationFrac','BrainstemCoordEnergyFrac', ...
    'LateralityIndexActivation','LateralityIndexEnergy', ...
    'TinyPosteriorFossaFlag','TinyBrainstemLikeFlag', ...
    'InferiorFocalFlag','BrainstemReviewFlag', ...
    'StrongLateralityFlag','AnatomicalReviewFlag'};
for k = 1:numel(coordinateFields)
    field = coordinateFields{k};
    verifyEqual(testCase, headerTable.(field), manualTable.(field), ...
        'AbsTol', 1e-12, field);
end
verifyEqual(testCase, headerEvaluation.CoordinateInfo.Affine, ...
    manualEvaluation.CoordinateInfo.Affine');
verifyEqual(testCase, headerEvaluation.CoordinateInfo.Source, ...
    "NIfTI Transform.T (zero-based indices)");
end

function testManualAndSpmAffinesProduceIdenticalCoordinates(testCase)
dims = testCase.TestData.VolumeSize;
volume = zeros(dims);
volume(1,1,1) = 10;
volume(5,5,5) = 8;
volume(9,9,9) = 6;
maps = cat(4, volume, -volume);
manualAffine = testCase.TestData.Affine;
spmAffine = manualAffine;
spmAffine(1:3,4) = manualAffine(1:3,4) - ...
    manualAffine(1:3,1:3) * ones(3,1);
headerInfo = struct('mat', spmAffine);

[manualEvaluation, manualTable] = evaluate_COMPASS_anatomy( ...
    maps, true(dims), testCase.TestData.AtlasDirectory, [], manualAffine);
[spmEvaluation, spmTable] = evaluate_COMPASS_anatomy( ...
    maps, true(dims), testCase.TestData.AtlasDirectory, headerInfo, []);
manualTable = sortrows(manualTable, 'IC');
spmTable = sortrows(spmTable, 'IC');

coordinateFields = { ...
    'PosteriorFossaActivationFrac','PosteriorFossaEnergyFrac', ...
    'InferiorActivationFrac','InferiorEnergyFrac', ...
    'DeepInferiorActivationFrac','DeepInferiorEnergyFrac', ...
    'BrainstemCoordActivationFrac','BrainstemCoordEnergyFrac', ...
    'LateralityIndexActivation','LateralityIndexEnergy', ...
    'TinyPosteriorFossaFlag','TinyBrainstemLikeFlag', ...
    'InferiorFocalFlag','BrainstemReviewFlag', ...
    'StrongLateralityFlag','AnatomicalReviewFlag'};
for k = 1:numel(coordinateFields)
    field = coordinateFields{k};
    verifyEqual(testCase, spmTable.(field), manualTable.(field), ...
        'AbsTol', 1e-12, field);
end
verifyEqual(testCase, spmEvaluation.CoordinateInfo.Affine, spmAffine);
verifyEqual(testCase, spmEvaluation.CoordinateInfo.Source, "HInfo_data.mat");
verifyEqual(testCase, manualEvaluation.CoordinateInfo.Source, ...
    "manual_mni_affine");
end

function write_anatomy_fixture(root, rightCortex, leftVentricle)
dims = size(rightCortex);

cortical = zeros([dims 48], 'single');
cortical(:,:,:,1) = single(rightCortex);

subcortical = zeros([dims 21], 'single');
subcortical(:,:,:,3) = single(leftVentricle);

cerebellum = zeros(dims, 'single');
yeo7 = zeros(dims, 'uint8');
yeo7(rightCortex) = 1;

niftiwrite(cortical, fullfile(root, ...
    'HarvardOxford_cort_prob_3mm.nii'), 'Compressed', true);
niftiwrite(subcortical, fullfile(root, ...
    'HarvardOxford_sub_prob_3mm.nii'), 'Compressed', true);
niftiwrite(cerebellum, fullfile(root, ...
    'Cerebellum_MNIfnirt_prob_3mm.nii'), 'Compressed', true);
niftiwrite(yeo7, fullfile(root, ...
    'Yeo2011_7Networks_3mm.nii'), 'Compressed', true);
end


function write_domain_fixture(root, dims, markers)
cortical = zeros([dims 48], 'single');
% Heschl's gyrus is volume 45 in the configured Harvard--Oxford labels.
cortical(markers(2,1),markers(2,2),markers(2,3),45) = 0.8;

subcortical = zeros([dims 21], 'single');
% Left thalamus is volume 4 in the configured subcortical labels.
subcortical(markers(1,1),markers(1,2),markers(1,3),4) = 0.6;

cerebellum = zeros(dims, 'single');
cerebellum(markers(7,1),markers(7,2),markers(7,3)) = 0.75;

yeo7 = zeros(dims, 'uint8');
yeo7(markers(3,1),markers(3,2),markers(3,3)) = 2;
yeo7(markers(4,1),markers(4,2),markers(4,3)) = 1;
yeo7(markers(5,1),markers(5,2),markers(5,3)) = 6;
yeo7(markers(6,1),markers(6,2),markers(6,3)) = 7;

niftiwrite(cortical, fullfile(root, ...
    'HarvardOxford_cort_prob_3mm.nii'), 'Compressed', true);
niftiwrite(subcortical, fullfile(root, ...
    'HarvardOxford_sub_prob_3mm.nii'), 'Compressed', true);
niftiwrite(cerebellum, fullfile(root, ...
    'Cerebellum_MNIfnirt_prob_3mm.nii'), 'Compressed', true);
niftiwrite(yeo7, fullfile(root, ...
    'Yeo2011_7Networks_3mm.nii'), 'Compressed', true);
end
