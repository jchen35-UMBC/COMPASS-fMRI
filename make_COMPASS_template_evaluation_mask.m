function Out = make_COMPASS_template_evaluation_mask(COMPASS,Frozen,C)
%MAKE_COMPASS_TEMPLATE_EVALUATION_MASK Build the reported common mask.
%   The template-utility comparison uses the intersection of all six
%   COMPASS functional masks and nonzero support from at least one
%   NeuroMark template.

arguments
    COMPASS (1,1) struct
    Frozen (1,1) struct
    C (1,1) struct
end

if ~isfolder(C.BlindComparisonDirectory)
    mkdir(C.BlindComparisonDirectory);
end

runKeys = fieldnames(COMPASS);
sixRunMask = [];
for k = 1:numel(runKeys)
    runMask = logical(squeeze(COMPASS.(runKeys{k}).func_mask));
    if isempty(sixRunMask), sixRunMask = true(size(runMask)); end
    if ~isequal(size(runMask),size(sixRunMask))
        error('COMPASS:TemplateUtilityMaskGridMismatch', ...
            'Run %s has a different mask size.',runKeys{k});
    end
    sixRunMask = sixRunMask & runMask;
end

row = find(string(Frozen.BankTable.Bank) == "Neuromark",1);
if isempty(row)
    error('COMPASS:MissingNeuromarkBank', ...
        'The frozen bank manifest does not contain NeuroMark.');
end
neuromarkFile = string(Frozen.BankTable.File(row));
neuromark = niftiread(neuromarkFile);
if ndims(neuromark) ~= 4 || size(neuromark,4) ~= 53
    error('COMPASS:InvalidNeuromarkBank', ...
        'Expected 53 NeuroMark maps; found size %s.',mat2str(size(neuromark)));
end
neuromarkSupport = all(isfinite(neuromark),4) & any(neuromark ~= 0,4);
primaryMask = sixRunMask & neuromarkSupport;
if nnz(primaryMask) < C.MinEvaluationVoxels
    error('COMPASS:TemplateUtilityMaskTooSmall', ...
        'The evaluation mask contains fewer than %d voxels.', ...
        C.MinEvaluationVoxels);
end

Mask = "Primary";
Definition = string(C.PrimaryMaskMode);
Voxels = nnz(primaryMask);
SixRunIntersectionVoxels = nnz(sixRunMask);
NeuromarkSupportVoxels = nnz(neuromarkSupport);
MaskAudit = table(Mask,Definition,Voxels,SixRunIntersectionVoxels, ...
    NeuromarkSupportVoxels);

maskFile = fullfile(C.BlindComparisonDirectory, ...
    'template_utility_primary_mask.nii');
referenceFile = string(Frozen.SourceNiftiFile);
if isfile(maskFile)
    existing = logical(niftiread(maskFile));
    if ~isequal(existing,primaryMask)
        error('COMPASS:TemplateUtilityMaskConflict', ...
            'Existing evaluation mask differs: %s',maskFile);
    end
else
    write_COMPASS_nifti_strict(single(primaryMask),string(maskFile), ...
        referenceFile,ForceOverwrite=false,VerifyRoundTrip=true);
end

Out = struct();
Out.SchemaVersion = C.SchemaVersion;
Out.Options = C;
Out.Masks = struct('Primary',primaryMask);
Out.MaskAudit = MaskAudit;
Out.MaskFile = string(maskFile);

save(fullfile(C.BlindComparisonDirectory, ...
    'COMPASS_template_evaluation_mask.mat'),'Out','-v7.3');
writetable(MaskAudit,fullfile(C.BlindComparisonDirectory, ...
    'evaluation_mask_audit.csv'));
end
