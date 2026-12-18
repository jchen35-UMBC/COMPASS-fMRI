function tests = test_COMPASS_tissue
%TEST_COMPASS_TISSUE Small analytic checks of tissue evidence and tiering.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = tempname;
mkdir(root);
testCase.TestData.MaskDirectory = root;
testCase.TestData.VolumeSize = [9 9 9];

signal = false(testCase.TestData.VolumeSize);
signal(2:4,2:4,2:4) = true;
artifact = false(testCase.TestData.VolumeSize);
artifact(6:8,6:8,6:8) = true;
testCase.TestData.SignalMask = signal;
testCase.TestData.ArtifactMask = artifact;

write_tissue_fixture(root, signal, artifact);
end

function teardownOnce(testCase)
root = testCase.TestData.MaskDirectory;
if isfolder(root)
    rmdir(root, 's');
end
end

function testSignalAndArtifactComponentsReceiveExpectedTiers(testCase)
signal = testCase.TestData.SignalMask;
artifact = testCase.TestData.ArtifactMask;
dims = testCase.TestData.VolumeSize;

maps = zeros([dims 2]);
maps(:,:,:,1) = 10 * signal;
maps(:,:,:,2) = 10 * artifact;

[~, tableOut] = evaluate_COMPASS_tissue( ...
    maps, true(dims), testCase.TestData.MaskDirectory);
tableOut = sortrows(tableOut, 'IC');

verifyEqual(testCase, tableOut.TissueTier, [1;4]);
verifyTrue(testCase, tableOut.SignalEnergyGreater(1));
verifyTrue(testCase, tableOut.SignalActivationGreater(1));
verifyTrue(testCase, tableOut.HardArtifactTissue(2));
verifyEqual(testCase, tableOut.SignalActivation(1), 1, 'AbsTol', 1e-12);
verifyEqual(testCase, tableOut.ArtifactActivation(2), 1, 'AbsTol', 1e-12);
end

function testEnergyFractionsMatchDirectCalculation(testCase)
signal = testCase.TestData.SignalMask;
artifact = testCase.TestData.ArtifactMask;
dims = testCase.TestData.VolumeSize;

volume = 10 * double(signal);
[~, tableOut] = evaluate_COMPASS_tissue( ...
    cat(4, volume, -volume), true(dims), ...
    testCase.TestData.MaskDirectory);
tableOut = sortrows(tableOut, 'IC');

deviation = abs(volume - mean(volume(:)));
signalEnergy = sum(deviation(signal));
artifactEnergy = sum(deviation(artifact));
expectedSignalFraction = signalEnergy / (signalEnergy + artifactEnergy);

verifyEqual(testCase, tableOut.EnergySignalFrac(1), ...
    expectedSignalFraction, 'AbsTol', 1e-10);
verifyEqual(testCase, tableOut.ArtifactEnergyFrac(1), ...
    1 - expectedSignalFraction, 'AbsTol', 1e-10);
end

function testTissueEvidenceIsInvariantToComponentSign(testCase)
signal = testCase.TestData.SignalMask;
dims = testCase.TestData.VolumeSize;

maps = zeros([dims 2]);
maps(:,:,:,1) = 10 * signal;
maps(:,:,:,2) = -maps(:,:,:,1);

[~, tableOut] = evaluate_COMPASS_tissue( ...
    maps, true(dims), testCase.TestData.MaskDirectory);
tableOut = sortrows(tableOut, 'IC');

fields = {'TissueTier','SignalEnergy','ArtifactEnergy', ...
    'SignalActivation','ArtifactActivation'};
for k = 1:numel(fields)
    verifyEqual(testCase, tableOut.(fields{k})(1), ...
        tableOut.(fields{k})(2), 'AbsTol', 1e-12);
end
end

function testMaskUnionsUseRolesMaxProbabilityAndFunctionalMask(testCase)
root = tempname;
mkdir(root);
cleanup = onCleanup(@() rmdir(root, 's'));
dims = [4 4 4];
funcMask = true(dims);
funcMask(4,4,4) = false;

binary = struct();
probability = struct();
labels = {'GM','GMWMlenient','WM','CSF','Edge', ...
    'Susceptibility','Subepe','OutbrainOnly','NotGM'};
for k = 1:numel(labels)
    binary.(labels{k}) = false(dims);
    probability.(labels{k}) = zeros(dims);
end

binary.GM(1,1,1) = true;
binary.GM(4,4,4) = true; % Must be removed by the functional mask.
binary.GMWMlenient(1,1,2) = true;
binary.WM(1,1,3) = true;
binary.CSF(1,2,1) = true;
binary.Edge(1,2,2) = true;
binary.NotGM(1,2,3) = true;

probability.GM(1,1,1) = 0.4;
probability.GM(1,1,2) = 0.3;
probability.GM(4,4,4) = 1;
probability.GMWMlenient(1,1,1) = 0.6;
probability.GMWMlenient(1,1,2) = 0.8;
probability.WM(1,1,3) = 0.7;
probability.CSF(1,2,1) = 0.5;
probability.Edge(1,2,1) = 0.7;
probability.Edge(1,2,2) = 0.9;
probability.NotGM(1,2,3) = 0.4;

write_tissue_region_structs(root, labels, binary, probability);
maps = zeros([dims 2]);
maps(1,1,1,1) = 5;
maps(1,2,1,2) = 5;
[evaluation, ~] = evaluate_COMPASS_tissue(maps, funcMask, root);

expectedSignalBinary = false(dims);
expectedSignalBinary(1,1,1:2) = true;
expectedArtifactBinary = false(dims);
expectedArtifactBinary(1,2,1:2) = true;
expectedDiagnosticBinary = false(dims);
expectedDiagnosticBinary(1,1,3) = true;
expectedDiagnosticBinary(1,2,3) = true;

expectedSignalProb = zeros(dims);
expectedSignalProb(1,1,1) = 0.6;
expectedSignalProb(1,1,2) = 0.8;
expectedArtifactProb = zeros(dims);
expectedArtifactProb(1,2,1) = 0.7;
expectedArtifactProb(1,2,2) = 0.9;

verifyEqual(testCase, evaluation.Masks.Union.SignalBinary, ...
    expectedSignalBinary);
verifyEqual(testCase, evaluation.Masks.Union.ArtifactBinary, ...
    expectedArtifactBinary);
verifyEqual(testCase, evaluation.Masks.Union.DiagnosticBinary, ...
    expectedDiagnosticBinary);
verifyEqual(testCase, evaluation.Masks.Union.SignalProb, ...
    expectedSignalProb, 'AbsTol', 1e-7);
verifyEqual(testCase, evaluation.Masks.Union.ArtifactProb, ...
    expectedArtifactProb, 'AbsTol', 1e-7);
verifyEqual(testCase, evaluation.Masks.Union.SignalProb(4,4,4), 0);
clear cleanup;
end

function write_tissue_fixture(root, signal, artifact)
regions = { ...
    'GM', signal; ...
    'GMWMlenient', false(size(signal)); ...
    'WM', false(size(signal)); ...
    'CSF', artifact; ...
    'Edge', false(size(signal)); ...
    'Susceptibility', false(size(signal)); ...
    'Subepe', false(size(signal)); ...
    'OutbrainOnly', false(size(signal)); ...
    'NotGM', false(size(signal))};

for k = 1:size(regions,1)
    label = regions{k,1};
    mask = regions{k,2};
    niftiwrite(uint8(mask), fullfile(root, label + "_mask.nii"), ...
        'Compressed', true);
    niftiwrite(single(mask), fullfile(root, label + "_prob.nii"), ...
        'Compressed', true);
end
end


function write_tissue_region_structs(root, labels, binary, probability)
for k = 1:numel(labels)
    label = labels{k};
    niftiwrite(uint8(binary.(label)), ...
        fullfile(root, label + "_mask.nii"), 'Compressed', true);
    niftiwrite(single(probability.(label)), ...
        fullfile(root, label + "_prob.nii"), 'Compressed', true);
end
end
