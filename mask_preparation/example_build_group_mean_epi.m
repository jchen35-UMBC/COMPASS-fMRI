% Example only. Replace the three paths with authorized local inputs.
% No study data are distributed with COMPASS.

datasetRoot = "/authorized/path/to/preprocessed_4D_fMRI";
giftFunctionalMask = "/authorized/path/to/dataset_GIFT_mask.nii";
outputFile = "/private/output/path/dataset_group_meanEPI.nii.gz";

summary = build_COMPASS_group_mean_epi( ...
    datasetRoot,giftFunctionalMask,outputFile);
disp(summary);
