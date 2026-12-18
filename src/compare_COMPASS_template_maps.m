function [signedCorrelation, absoluteCorrelation, signAlignedMaps] = ...
    compare_COMPASS_template_maps(subjectMaps, templates)
%COMPARE_COMPASS_TEMPLATE_MAPS Compare corresponding constrained maps/priors.
% Inputs contain one standardized spatial map per row. The function
% returns the corresponding-row Pearson correlations and sign-aligns each
% subject map to its prior. This is the per-subject calculation used by the
% template-utility experiment before group averaging.

if ~isnumeric(subjectMaps) || ~isnumeric(templates) || ...
        ~ismatrix(subjectMaps) || ~ismatrix(templates) || ...
        ~isequal(size(subjectMaps), size(templates))
    error('COMPASS:TemplateMapSize', ...
        'Subject maps and templates must be equal-sized numeric matrices.');
end
if size(subjectMaps,2) < 2 || ...
        any(~isfinite(subjectMaps),'all') || any(~isfinite(templates),'all')
    error('COMPASS:TemplateMapContent', ...
        'Template-map inputs must contain at least two finite voxels.');
end

voxelCount = size(subjectMaps,2);
signedCorrelation = sum(subjectMaps .* templates,2)' / (voxelCount-1);
signedCorrelation = max(-1,min(1,signedCorrelation));
absoluteCorrelation = abs(signedCorrelation);

signAlignedMaps = subjectMaps;
signAlignedMaps(signedCorrelation < 0,:) = ...
    -signAlignedMaps(signedCorrelation < 0,:);
end
