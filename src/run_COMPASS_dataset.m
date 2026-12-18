function R = run_COMPASS_dataset(cfg)
%RUN_COMPASS_DATASET Characterize one component decomposition with COMPASS.
%
% cfg fields:
%   cfg.name
%   cfg.algorithm
%   cfg.ic_file
%   cfg.ic_temporal_file
%   cfg.func_mask_file
%   cfg.mask_dir
%   cfg.TR
%   cfg.out_dir
%   cfg.ResultsPrefix     optional; defaults to <name>_<algorithm>
%   cfg.ForceOverwrite   optional; defaults to false
%   cfg.SaveResult       optional; defaults to true
%   cfg.COMPASSConfig    optional strict override of reference policy

algorithm = get_cfg_text(cfg, {'algorithm', 'Algorithm'}, "Unknown");
results_prefix = get_cfg_text(cfg, {'ResultsPrefix', 'results_prefix'}, ...
    string(cfg.name) + "_" + algorithm);
force_overwrite = get_cfg_logical(cfg, {'ForceOverwrite', 'force_overwrite'}, false);
save_result = get_cfg_logical(cfg, {'SaveResult', 'save_result'}, true);

COMPASSConfig = make_COMPASS_reference_config();
if isfield(cfg, 'COMPASSConfig') && ~isempty(cfg.COMPASSConfig)
    COMPASSConfig = merge_COMPASS_config(COMPASSConfig, cfg.COMPASSConfig);
end
validate_COMPASS_config(COMPASSConfig);

required_files = [string(cfg.ic_file); string(cfg.func_mask_file)];
missing_required = required_files(~isfile(required_files));
if ~isempty(missing_required)
    error('COMPASS:MissingRequiredInput', ...
        'Missing required input for %s: %s', results_prefix, ...
        strjoin(missing_required, ', '));
end
if ~isfolder(cfg.mask_dir)
    error('COMPASS:MissingMaskDirectory', ...
        'Missing CICADA mask directory for %s: %s', ...
        results_prefix, cfg.mask_dir);
end
if ~isfile(cfg.ic_temporal_file)
    error('COMPASS:MissingTemporalInput', ...
        'Reconstructed or supplied temporal input is missing for %s: %s', ...
        results_prefix,cfg.ic_temporal_file);
end

% Resolve and protect the result target before performing expensive work.
save_file = "";
if save_result && isfield(cfg, 'out_dir') && ~isempty(cfg.out_dir)
    save_file = fullfile(string(cfg.out_dir), results_prefix + "_COMPASS_results.mat");
    if isfile(save_file) && ~force_overwrite
        error('COMPASS:OutputExists', ...
            ['Refusing to overwrite an existing COMPASS result:\n%s\n', ...
             'Set cfg.ForceOverwrite = true to replace it explicitly.'], ...
            save_file);
    end
end

fprintf('\n==============================\n');
fprintf('Running COMPASS-fMRI: %s (%s)\n', cfg.name, algorithm);
fprintf('==============================\n');

ic_file          = cfg.ic_file;
ic_temporal_file = cfg.ic_temporal_file;
func_mask_file   = cfg.func_mask_file;
mask_dir         = cfg.mask_dir;
manual_mni_affine = [];
if isfield(cfg, 'ManualMNIAffine')
    manual_mni_affine = cfg.ManualMNIAffine;
end

% ---------------------------------------------------------
% Load data
% ---------------------------------------------------------
if get_cfg_logical(cfg, {'UseNativeNiftiReader'}, false)
    % The portable example writes unscaled NIfTI arrays with MATLAB.
    component_nifti_info = niftiinfo(ic_file);
    HInfo_data = component_nifti_info;
    HInfo_temporal_data = niftiinfo(ic_temporal_file);
    ic_data = double(niftiread(component_nifti_info));
    ic_temporal_data = double(niftiread(HInfo_temporal_data));
else
    [ic_data, HInfo_data] = load_IC_spatial_maps(ic_file);
    % Keep MATLAB's native NIfTI metadata as well as the GIFT/SPM-style header.
    % The latter commonly stores its affine in .mat rather than .Transform.T.
    component_nifti_info = niftiinfo(ic_file);
    [ic_temporal_data, HInfo_temporal_data] = ...
        load_IC_temporal_maps(ic_temporal_file);
end
func_mask = load_func_mask(func_mask_file);

atlas_files = {
    fullfile(cfg.AtlasDir, 'HarvardOxford_cort_prob_3mm.nii.gz')
    fullfile(cfg.AtlasDir, 'HarvardOxford_sub_prob_3mm.nii.gz')
    fullfile(cfg.AtlasDir, 'Cerebellum_MNIfnirt_prob_3mm.nii.gz')
    fullfile(cfg.AtlasDir, 'Yeo2011_7Networks_3mm.nii.gz')
};
strict_geometry = get_cfg_logical(cfg, ...
    {'StrictGeometryValidation'}, true);
GeometryValidation = validate_COMPASS_geometry( ...
    ic_file, func_mask_file, atlas_files, strict_geometry);

expected_nIC = get_cfg_number(cfg, ...
    {'ExpectedNComponents', 'numIC'}, size(ic_data, 4));
if size(ic_data, 4) ~= expected_nIC
    error('COMPASS:UnexpectedComponentCount', ...
        '%s contains %d components; expected %d.', ...
        results_prefix, size(ic_data, 4), expected_nIC);
end

[TissueEval, T_tissue] = evaluate_COMPASS_tissue( ...
    ic_data, func_mask, mask_dir, COMPASSConfig.Tissue);
[SpatialEval, T_spatial] = evaluate_COMPASS_spatial( ...
    ic_data, func_mask, COMPASSConfig.Spatial);
[TemporalEval, T_temporal] = evaluate_COMPASS_temporal( ...
    ic_temporal_data, size(ic_data,4), cfg.TR, COMPASSConfig.Temporal);

% Guard against accidental replacement of the configured dataset TR inside
% the temporal module.
if TemporalEval.Config.use_TR_dependent_features && ...
        TemporalEval.Config.TR ~= cfg.TR
    error('COMPASS:TemporalTRMismatch', ...
        'Configured TR (%g) differs from temporal-analysis TR (%g).', ...
        cfg.TR, TemporalEval.Config.TR);
end
[AnatomicalEval, T_anatomy] = evaluate_COMPASS_anatomy( ...
    ic_data, func_mask, cfg.AtlasDir, component_nifti_info, ...
    manual_mni_affine, COMPASSConfig.Anatomy);
[ComponentPriority, ComponentPriorityTable] = ...
    classify_COMPASS_components( ...
    T_tissue, T_spatial, T_temporal, T_anatomy, ...
    COMPASSConfig.Priority);

AlignmentOverlayFile = "";
if get_cfg_logical(cfg, {'GenerateAlignmentOverlay'}, true)
    if ~isfolder(cfg.out_dir)
        mkdir(cfg.out_dir);
    end
    AlignmentOverlayFile = fullfile(string(cfg.out_dir), ...
        results_prefix + "_geometry_overlay.png");
    try
        make_COMPASS_alignment_overlay(ic_data, func_mask, ...
            AnatomicalEval.AtlasFiles.HO_cort_prob, ...
            AnatomicalEval.AtlasFiles.Yeo7, ...
            AlignmentOverlayFile, results_prefix);
    catch ME
        warning('COMPASS:AlignmentOverlayFailed', ...
            'Could not create alignment overlay for %s: %s', ...
            results_prefix, ME.message);
        AlignmentOverlayFile = "";
    end
end

% ---------------------------------------------------------
% Package outputs
% ---------------------------------------------------------
R = struct();

R.name = cfg.name;
R.Dataset = string(cfg.name);
R.Algorithm = algorithm;
R.ResultsPrefix = results_prefix;
R.TR = cfg.TR;
R.TemporalTRUsed = TemporalEval.Config.TR;
R.COMPASSConfig = COMPASSConfig;
R.COMPASSConfigSchemaVersion = COMPASSConfig.SchemaVersion;

R.ic_file = ic_file;
R.ic_temporal_file = ic_temporal_file;
R.TemporalInputSHA256 = string(COMPASS_sha256_file(ic_temporal_file));
R.func_mask_file = func_mask_file;
R.mask_dir = mask_dir;

R.ic_data = ic_data;
R.HInfo_data = HInfo_data;
R.ComponentNiftiInfo = component_nifti_info;
R.ic_temporal_data = ic_temporal_data;
R.HInfo_temporal_data = HInfo_temporal_data;
R.func_mask = func_mask;
R.GeometryValidation = GeometryValidation;
R.AlignmentOverlayFile = AlignmentOverlayFile;

% Module outputs
R.TissueEval = TissueEval;
R.SpatialEval = SpatialEval;
R.TemporalEval = TemporalEval;
R.AnatomicalEval = AnatomicalEval;
R.ComponentPriority = ComponentPriority;
R.ComponentPriorityTable = ComponentPriorityTable;

R.T_tissue = T_tissue;
R.T_spatial = T_spatial;
R.T_temporal = T_temporal;
R.T_anatomy = T_anatomy;

% Save result
if save_result && strlength(save_file) > 0
    if ~isfolder(cfg.out_dir)
        mkdir(cfg.out_dir);
    end

    temp_file = save_file + ".tmp";
    temp_cleanup = onCleanup(@() delete_if_present(temp_file));
    save(temp_file, 'R', '-v7.3');
    [move_ok, move_msg] = movefile(temp_file, save_file, 'f');
    if ~move_ok
        error('COMPASS:ResultMoveFailed', ...
            'Could not finalize COMPASS result %s: %s', save_file, move_msg);
    end
    clear temp_cleanup;
    fprintf('Saved: %s\n', save_file);
end

fprintf('Finished COMPASS-fMRI: %s (%s)\n', cfg.name, algorithm);
end

function value = get_cfg_text(cfg, candidates, default_value)
value = string(default_value);
for k = 1:numel(candidates)
    field_name = candidates{k};
    if isfield(cfg, field_name) && ~isempty(cfg.(field_name))
        value = string(cfg.(field_name));
        return;
    end
end
end

function value = get_cfg_logical(cfg, candidates, default_value)
value = logical(default_value);
for k = 1:numel(candidates)
    field_name = candidates{k};
    if isfield(cfg, field_name) && ~isempty(cfg.(field_name))
        candidate = cfg.(field_name);
        if ~(islogical(candidate) || isnumeric(candidate)) || ~isscalar(candidate)
            error('COMPASS:InvalidConfiguration', ...
                'Configuration field %s must be a scalar logical value.', field_name);
        end
        value = logical(candidate);
        return;
    end
end
end

function value = get_cfg_number(cfg, candidates, default_value)
value = default_value;
for k = 1:numel(candidates)
    field_name = candidates{k};
    if isfield(cfg, field_name) && ~isempty(cfg.(field_name))
        candidate = cfg.(field_name);
        if ~isnumeric(candidate) || ~isscalar(candidate) || ~isfinite(candidate)
            error('COMPASS:InvalidConfiguration', ...
                'Configuration field %s must be a finite numeric scalar.', ...
                field_name);
        end
        value = double(candidate);
        return;
    end
end
end

function delete_if_present(file_name)
if isfile(file_name)
    delete(file_name);
end
end
