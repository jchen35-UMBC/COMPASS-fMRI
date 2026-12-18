function tests = test_COMPASS_mask_preparation
% Portable known-answer checks for the dataset mask-preparation boundary.
tests = functiontests(localfunctions);
end

function testGroupMeanMatchesProductionCalculation(testCase)
temporaryRoot = string(tempname);
mkdir(temporaryRoot);
cleanup = onCleanup(@()remove_if_present(temporaryRoot));

mask = true(2,2,2);
mask(2,2,2) = false;
maskFile = fullfile(temporaryRoot,"gift_mask.nii");
niftiwrite(uint8(mask),maskFile);

first = zeros(2,2,2,3,"single");
first(:,:,:,1) = 2;
first(:,:,:,2) = 4;
first(:,:,:,3) = 6;
second = zeros(2,2,2,2,"single");
second(:,:,:,1) = 4;
second(:,:,:,2) = 12;
niftiwrite(first,fullfile(temporaryRoot,"subject_01_bold.nii"));
niftiwrite(second,fullfile(temporaryRoot,"subject_02_bold.nii"));

% These files exercise the same exclusions used by the production code.
niftiwrite(single(ones(2,2,2,2)), ...
    fullfile(temporaryRoot,"subject_mean_epi.nii"));
niftiwrite(single(ones(2,2,2)), ...
    fullfile(temporaryRoot,"anat_seg.nii"));

outputFile = fullfile(temporaryRoot,"group_meanEPI.nii.gz");
summary = build_COMPASS_group_mean_epi(temporaryRoot,maskFile,outputFile);

% Subject temporal means are 4 and 8; each normalizes to an image of ones.
actual = single(niftiread(outputFile));
verifyEqual(testCase,actual,ones(2,2,2,"single"),'AbsTol',1e-6);
verifyEqual(testCase,summary.AcceptedCount,2);
verifyEqual(testCase,summary.CandidateCount,5);
verifyEqual(testCase,sort(summary.Included.NormalizationMedian),[4;8]);
verifyEqual(testCase,summary.OutputFileName,"group_meanEPI.nii.gz");

base = fullfile(temporaryRoot,"group_meanEPI");
included = readtable(base+"_included_files.csv",TextType="string");
rejected = readtable(base+"_rejected_files.csv",TextType="string");
verifyEqual(testCase,included.Properties.VariableNames, ...
    {'CandidateIndex','Timepoints','NormalizationMedian'});
verifyEqual(testCase,rejected.Properties.VariableNames, ...
    {'CandidateIndex','Reason','Detail'});
verifyFalse(testCase,contains(string(fileread( ...
    base+"_included_files.csv")),temporaryRoot));
verifyFalse(testCase,contains(string(fileread( ...
    base+"_rejected_files.csv")),temporaryRoot));
verifyFalse(testCase,isfile(base+"_private_included_paths.csv"));
end

function testMaskSetValidatorAcceptsRequiredPairs(testCase)
temporaryRoot = string(tempname);
mkdir(temporaryRoot);
cleanup = onCleanup(@()remove_if_present(temporaryRoot));

functionalMask = fullfile(temporaryRoot,"functional_mask.nii");
niftiwrite(uint8(ones(3,3,3)),functionalMask);
labels = ["GM","GMWMlenient","WM","CSF","Edge", ...
    "Susceptibility","Subepe","OutbrainOnly","NotGM"];
for label = labels
    niftiwrite(uint8(ones(3,3,3)), ...
        fullfile(temporaryRoot,label+"_mask.nii"));
    niftiwrite(single(0.5*ones(3,3,3)), ...
        fullfile(temporaryRoot,label+"_prob.nii"));
end

report = validate_COMPASS_tissue_mask_set( ...
    temporaryRoot,functionalMask);
verifyEqual(testCase,height(report),18);
verifyTrue(testCase,all(report.Exists));
verifyTrue(testCase,all(report.DimensionsMatch));
verifyTrue(testCase,all(report.AffineMatches));
verifyTrue(testCase,all(report.ValueRangeValid));
verifyTrue(testCase,all(report.BinaryValuesValid));
end

function remove_if_present(pathName)
if isfolder(pathName)
    rmdir(pathName,'s');
end
end
