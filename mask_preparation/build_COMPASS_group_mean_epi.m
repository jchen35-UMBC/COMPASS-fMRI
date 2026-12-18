function Summary = build_COMPASS_group_mean_epi( ...
    datasetRoot, giftMaskFile, outputFile, options)
%BUILD_COMPASS_GROUP_MEAN_EPI Build the functional-intensity reference.
%   This is the portable release form of the production calculation used
%   for GSP, BSNIP2, and HCP. Each compatible 4-D fMRI file is temporally
%   averaged, divided by its median positive mean-EPI intensity inside the
%   dataset GIFT functional mask, and given equal weight in the group mean.
%
%   The default audit files intentionally omit source paths and identifiers.
%   Set WritePrivatePathAudit=true only for a protected local rerun; never
%   distribute that private audit with the public software package.

arguments
    datasetRoot (1,1) string
    giftMaskFile (1,1) string
    outputFile (1,1) string
    options.WritePrivatePathAudit (1,1) logical = false
    options.Overwrite (1,1) logical = false
end

transformTolerance = 1e-4;
minimumTimepoints = 2;

if ~isfolder(datasetRoot)
    error("COMPASS:MaskPreparation:MissingDatasetRoot", ...
        "Dataset root does not exist: %s", datasetRoot);
end
if ~isfile(giftMaskFile)
    error("COMPASS:MaskPreparation:MissingFunctionalMask", ...
        "GIFT functional mask does not exist: %s", giftMaskFile);
end

maskInfo = niftiinfo(giftMaskFile);
mask = logical(squeeze(niftiread(maskInfo)));
if ndims(mask) ~= 3
    error("COMPASS:MaskPreparation:InvalidFunctionalMask", ...
        "Expected a 3-D GIFT functional mask: %s", giftMaskFile);
end

referenceSize = size(mask);
referenceTransform = double(maskInfo.Transform.T);

niiFiles = dir(fullfile(datasetRoot, "**", "*.nii"));
niiGzFiles = dir(fullfile(datasetRoot, "**", "*.nii.gz"));
files = [niiFiles; niiGzFiles];
candidatePaths = strings(numel(files),1);
for index = 1:numel(files)
    candidatePaths(index) = string(fullfile( ...
        files(index).folder,files(index).name));
end
candidatePaths = unique(candidatePaths,"stable");

if isempty(candidatePaths)
    error("COMPASS:MaskPreparation:NoNiftiCandidates", ...
        "No NIfTI files were found beneath %s.",datasetRoot);
end

fprintf("\nCOMPASS group functional-intensity reference\n");
fprintf("Candidate NIfTI files: %d\n",numel(candidatePaths));
fprintf("Reference dimensions: %s\n",mat2str(referenceSize));

groupSum = zeros(referenceSize,"double");
acceptedIndex = zeros(0,1);
acceptedPaths = strings(0,1);
acceptedTimepoints = zeros(0,1);
normalizationValues = zeros(0,1);
rejectedIndex = zeros(0,1);
rejectedPaths = strings(0,1);
rejectedReason = strings(0,1);
rejectedDetail = strings(0,1);

% These exclusions are retained from the production implementation. They
% prevent common derivative NIfTIs under a dataset tree from being treated
% as subject fMRI. Spatial geometry and dimensionality are checked again
% below rather than trusting filenames alone.
excludedTokens = [ ...
    "component_ica"
    "timecourses_ica"
    "subject_loadings"
    "meanepi"
    "mean_epi"
    "meanbold"
    "mean_bold"
    "funcmask"
    "brain_mask"
    "brainmask"
    "anat"
    "t1w"
    "t2w"
    "seg"
    "prob"
    ];

for index = 1:numel(candidatePaths)
    file = candidatePaths(index);
    lowerName = lower(file);
    excludeFile = false;
    for token = excludedTokens'
        if contains(lowerName,token)
            excludeFile = true;
            break
        end
    end
    if excludeFile
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"ExcludedByFilename","");
        continue
    end

    try
        info = niftiinfo(file);
    catch exception
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"UnreadableNifti", ...
            string(exception.message));
        continue
    end

    imageSize = double(info.ImageSize);
    if numel(imageSize) < 4 || imageSize(4) < minimumTimepoints
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"Not4DFunctional",mat2str(imageSize));
        continue
    end
    if ~isequal(imageSize(1:3),double(referenceSize))
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"SpatialSizeMismatch", ...
            mat2str(imageSize(1:3)));
        continue
    end

    candidateTransform = double(info.Transform.T);
    if ~isequal(size(candidateTransform),size(referenceTransform))
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"TransformSizeMismatch","");
        continue
    end
    transformDifference = max(abs( ...
        candidateTransform(:)-referenceTransform(:)));
    if transformDifference > transformTolerance
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"TransformMismatch",sprintf( ...
            "maximum matrix difference = %.8g",transformDifference));
        continue
    end

    try
        data = single(niftiread(info));
    catch exception
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"ReadFailure",string(exception.message));
        continue
    end

    subjectMean = mean(data,4,"omitnan");
    clear data
    valid = mask & isfinite(subjectMean) & subjectMean > 0;
    if nnz(valid) == 0
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"NoPositiveVoxelsInsideMask","");
        clear subjectMean
        continue
    end

    normalizationValue = median(double(subjectMean(valid)),"omitnan");
    if ~isfinite(normalizationValue) || normalizationValue <= 0
        [rejectedIndex,rejectedPaths,rejectedReason,rejectedDetail] = ...
            append_rejection(rejectedIndex,rejectedPaths,rejectedReason, ...
            rejectedDetail,index,file,"InvalidNormalizationMedian", ...
            string(normalizationValue));
        clear subjectMean
        continue
    end

    normalizedMean = double(subjectMean)./normalizationValue;
    normalizedMean(~isfinite(normalizedMean)) = 0;
    groupSum = groupSum + normalizedMean;
    acceptedIndex(end+1,1) = index; %#ok<AGROW>
    acceptedPaths(end+1,1) = file; %#ok<AGROW>
    acceptedTimepoints(end+1,1) = imageSize(4); %#ok<AGROW>
    normalizationValues(end+1,1) = normalizationValue; %#ok<AGROW>
    clear subjectMean normalizedMean
end

numberAccepted = numel(acceptedPaths);
if numberAccepted == 0
    error("COMPASS:MaskPreparation:NoAcceptedScans", ...
        "No compatible 4-D functional NIfTI files were accepted.");
end
groupMean = single(groupSum./numberAccepted);

outputDirectory = string(fileparts(outputFile));
if strlength(outputDirectory) > 0 && ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end
compressed = endsWith(outputFile,".nii.gz",IgnoreCase=true);
if compressed
    outputNii = extractBefore(outputFile,strlength(outputFile)-2);
    actualOutputFile = outputNii+".gz";
else
    outputNii = outputFile;
    actualOutputFile = outputNii;
end
if isfile(actualOutputFile)
    if ~options.Overwrite
        error("COMPASS:MaskPreparation:OutputExists", ...
            "Output already exists: %s",actualOutputFile);
    end
    delete(actualOutputFile);
end

outputInfo = maskInfo;
outputInfo.Datatype = "single";
outputInfo.ImageSize = referenceSize;
fieldsToRemove = ["Filename","Filemoddate","Filesize","Raw", ...
    "MultiplicativeScaling","AdditiveOffset"];
for field = fieldsToRemove
    if isfield(outputInfo,field), outputInfo = rmfield(outputInfo,field); end
end
niftiwrite(groupMean,outputNii,outputInfo,"Compressed",compressed);

outputBase = regexprep(actualOutputFile,'\.nii(\.gz)?$','');
Included = table(acceptedIndex,acceptedTimepoints,normalizationValues, ...
    'VariableNames',{'CandidateIndex','Timepoints','NormalizationMedian'});
Rejected = table(rejectedIndex,rejectedReason,rejectedDetail, ...
    'VariableNames',{'CandidateIndex','Reason','Detail'});
writetable(Included,outputBase+"_included_files.csv");
writetable(Rejected,outputBase+"_rejected_files.csv");

PublicSummary = struct();
PublicSummary.SchemaVersion = "COMPASS-group-mean-EPI-v1";
[~,outputName,outputExtension] = fileparts(actualOutputFile);
if outputExtension == ".gz"
    [~,nestedName,nestedExtension] = fileparts(outputName);
    PublicSummary.OutputFileName = nestedName+nestedExtension+outputExtension;
else
    PublicSummary.OutputFileName = outputName+outputExtension;
end
PublicSummary.ReferenceDimensions = referenceSize;
PublicSummary.CandidateCount = numel(candidatePaths);
PublicSummary.AcceptedCount = numberAccepted;
PublicSummary.RejectedCount = height(Rejected);
PublicSummary.Included = Included;
PublicSummary.Rejected = Rejected;
save(outputBase+"_summary.mat","PublicSummary");

if options.WritePrivatePathAudit
    PrivateIncluded = table(acceptedIndex,acceptedPaths, ...
        acceptedTimepoints,normalizationValues, ...
        'VariableNames',{'CandidateIndex','File','Timepoints', ...
        'NormalizationMedian'});
    PrivateRejected = table(rejectedIndex,rejectedPaths, ...
        rejectedReason,rejectedDetail, ...
        'VariableNames',{'CandidateIndex','File','Reason','Detail'});
    writetable(PrivateIncluded,outputBase+"_private_included_paths.csv");
    writetable(PrivateRejected,outputBase+"_private_rejected_paths.csv");
end

Summary = PublicSummary;
Summary.OutputFile = actualOutputFile;
Summary.DatasetRoot = datasetRoot;
Summary.GiftMaskFile = giftMaskFile;
fprintf("Accepted %d of %d candidates.\n", ...
    numberAccepted,numel(candidatePaths));
fprintf("Saved functional-intensity reference: %s\n",actualOutputFile);
end

function [indices,paths,reasons,details] = append_rejection( ...
    indices,paths,reasons,details,index,path,reason,detail)
indices(end+1,1) = index;
paths(end+1,1) = path;
reasons(end+1,1) = reason;
details(end+1,1) = detail;
end
