function catalog = make_COMPASS_dataset_catalog(environment)
%MAKE_COMPASS_DATASET_CATALOG Define the six manuscript decompositions.
%   CATALOG = MAKE_COMPASS_DATASET_CATALOG() resolves paths from the local
%   COMPASS environment. Pass MAKE_COMPASS_ENVIRONMENT(...) to use another
%   data or atlas location.

if nargin < 1 || isempty(environment)
    environment = make_COMPASS_environment();
end
if ~isstruct(environment) || ~all(isfield(environment, ...
        {'DataRoot','AtlasDirectory','TimecourseRoot'}))
    error('COMPASS:InvalidEnvironment', ...
        'environment must contain DataRoot, AtlasDirectory, and TimecourseRoot.');
end

mlspRoot = char(environment.DataRoot);
atlasDir = char(environment.AtlasDirectory);

% Dataset, algorithm, folder, spatial file, temporal file, functional mask,
% CICADA algorithm folder, TR, PCA1, PCA2, configured status, notes.
spec = {
    "GSP", "ERBM", "Output_GSP_All_ERBM", ...
        "GSP_ERBM_agg__component_ica_.nii", ...
        "GSP_ERBM_agg__timecourses_ica_.nii", ...
        "GSP_ERBMMask.nii", "erbm_ica", 3.00, 110, 100, ...
        "Expected", ""
    "GSP", "InfoMax", "Output_GSP_All_InfoMax", ...
        "GSP_InfoMax_agg__component_ica_.nii", ...
        "GSP_InfoMax_agg__timecourses_ica_.nii", ...
        "GSP_InfoMaxMask.nii", "infomax_ica", 3.00, 110, 100, ...
        "Expected", ""
    "HCP", "ERBM", "Output_HCP_All_ERBM", ...
        "HCP_ERBM_agg__component_ica_.nii", ...
        "HCP_ERBM_agg__timecourses_ica_.nii", ...
        "HCP_ERBMMask.nii", "erbm_ica", 0.72, 150, 100, ...
        "Expected", ""
    "HCP", "InfoMax", "Output_HCP_All_InfoMax", ...
        "HCP_InfoMax_agg__component_ica_.nii", ...
        "HCP_InfoMax_agg__timecourses_ica_.nii", ...
        "HCP_InfoMaxMask.nii", "infomax_ica", 0.72, 150, 100, ...
        "Expected", ""
    % BSNIP2 ERBM deliberately uses the historical ALL_ERBM names.
    "BSNIP2", "ERBM", "Output_BSNIP_All_ERBM", ...
        "ALL_ERBM_agg__component_ica_.nii", ...
        "ALL_ERBM_agg__timecourses_ica_.nii", ...
        "ALL_ERBMMask.nii", "erbm_ica", 2.00, 150, 100, ...
        "Expected", "Folder/file prefix is ALL_ERBM"
    "BSNIP2", "InfoMax", "Output_BSNIP2_All_InfoMax", ...
        "BSNIP2_InfoMax_agg__component_ica_.nii", ...
        "BSNIP2_InfoMax_agg__timecourses_ica_.nii", ...
        "BSNIP2_InfoMaxMask.nii", "infomax_ica", 2.00, 150, 100, ...
        "Expected", ""
};

nRuns = size(spec, 1);
catalog = repmat(struct(), nRuns, 1);

for k = 1:nRuns
    baseDir = fullfile(mlspRoot, char(spec{k, 3}));

    catalog(k).name = char(spec{k, 1});
    catalog(k).Dataset = string(spec{k, 1});
    catalog(k).algorithm = char(spec{k, 2});
    catalog(k).Algorithm = string(spec{k, 2});
    catalog(k).BaseDir = baseDir;
    catalog(k).ic_file = fullfile(baseDir, char(spec{k, 4}));
    catalog(k).AggregateTemporalFile = fullfile(baseDir, char(spec{k, 5}));
    catalog(k).PCAArchiveFolder = string(spec{k, 3});
    if catalog(k).PCAArchiveFolder == "Output_BSNIP_All_ERBM"
        catalog(k).PCAArchiveFolder = "Output_BSNIP2_All_ERBM";
    end
    prefix = extractBefore(string(spec{k,5}), "_agg__timecourses");
    suffix = "_pca_backprojected_mean_timecourses_ica_s_all_.nii";
    catalog(k).InitialFramesToExclude = 0;
    if catalog(k).Dataset == "HCP"
        suffix = "_pca_backprojected_mean_skip10_framewise_timecourses_ica_s_all_.nii";
        catalog(k).InitialFramesToExclude = 10;
    end
    catalog(k).ic_temporal_file = char(fullfile(environment.TimecourseRoot,prefix+suffix));
    catalog(k).func_mask_file = fullfile(baseDir, char(spec{k, 6}));
    catalog(k).mask_dir = fullfile(baseDir, 'CICADA_Masks', 'group', ...
        'ses1', char(spec{k, 7}), 'region_masks');
    catalog(k).TR = spec{k, 8};
    catalog(k).PCA1 = spec{k, 9};
    catalog(k).PCA2 = spec{k, 10};
    catalog(k).numIC = 100;
    catalog(k).ExpectedNComponents = 100;
    catalog(k).ActiveZThreshold = 1.96;
    catalog(k).AtlasDir = atlasDir;
    % Coordinate-derived anatomical flags must use the grid belonging to
    % the current dataset.  Only GSP has a separately verified manual
    % qform/sform; other datasets use the component NIfTI header.
    if catalog(k).Dataset == "GSP"
        catalog(k).ManualMNIAffine = [ ...
            -3  0  0   78; ...
             0  3  0 -112; ...
             0  0  3  -70; ...
             0  0  0    1];
    else
        catalog(k).ManualMNIAffine = [];
    end
    catalog(k).StrictGeometryValidation = true;
    catalog(k).GenerateAlignmentOverlay = true;
    catalog(k).ConfiguredStatus = string(spec{k, 11});
    catalog(k).Notes = string(spec{k, 12});
    catalog(k).ResultsPrefix = char(catalog(k).Dataset + "_" + catalog(k).Algorithm);
    catalog(k).out_dir = fullfile(baseDir, 'COMPASS_Results');
    catalog(k).ForceOverwrite = false;

    catalog(k).SpatialAvailable = isfile(catalog(k).ic_file);
    catalog(k).FunctionalMaskAvailable = isfile(catalog(k).func_mask_file);
    catalog(k).TimecourseAvailable = isfile(catalog(k).ic_temporal_file);
    catalog(k).CicadaMasksAvailable = isfolder(catalog(k).mask_dir);
    catalog(k).RequiredInputsAvailable = ...
        catalog(k).SpatialAvailable && ...
        catalog(k).FunctionalMaskAvailable && ...
        catalog(k).CicadaMasksAvailable;
    catalog(k).AllConfiguredInputsAvailable = ...
        catalog(k).RequiredInputsAvailable && ...
        catalog(k).TimecourseAvailable;
    catalog(k).UseTemporal = catalog(k).TimecourseAvailable && ...
        isfinite(catalog(k).TR) && catalog(k).TR > 0;

    if catalog(k).ConfiguredStatus == "Pending" && ...
            catalog(k).AllConfiguredInputsAvailable
        catalog(k).RunStatus = "Available";
    elseif catalog(k).ConfiguredStatus == "Pending"
        catalog(k).RunStatus = "Pending";
    elseif catalog(k).AllConfiguredInputsAvailable
        catalog(k).RunStatus = "Available";
    else
        catalog(k).RunStatus = "Unavailable";
    end
end

end
