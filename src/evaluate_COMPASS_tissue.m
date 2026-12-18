function [TissueEval, T_tissue] = evaluate_COMPASS_tissue( ...
    ic_data, func_mask, mask_dir, configOverride)
%EVALUATE_COMPASS_TISSUE Evaluate tissue and artifact-region evidence.
%   [EVALUATION, TABLE] = EVALUATE_COMPASS_TISSUE(IC_DATA, FUNC_MASK,
%   MASK_DIR) applies the reference tissue policy to a four-dimensional
%   component array. MASK_DIR must contain the CICADA-derived binary and
%   probability maps used by COMPASS.
%
%   A fourth input overrides fields in the reference tissue configuration.

if nargin < 4 || isempty(configOverride)
    configOverride = struct();
end

if ndims(ic_data) ~= 4
    error('COMPASS:InvalidSpatialData', ...
        'ic_data must be a four-dimensional component array.');
end
if ~isequal(size(func_mask), size(ic_data, 1:3))
    error('COMPASS:MaskSizeMismatch', ...
        'func_mask must match the spatial dimensions of ic_data.');
end
if ~isfolder(mask_dir)
    error('COMPASS:MissingMaskDirectory', ...
        'Tissue mask directory does not exist: %s', string(mask_dir));
end

fprintf('\n============================================================\n');
fprintf('Running tissue evaluation\n');
fprintf('Category: Tissue / artifact plausibility\n');
fprintf('============================================================\n');

% ------------------------------------------------------------
% Configuration
% ------------------------------------------------------------

referenceConfig = make_COMPASS_reference_config();
TissueConfig = referenceConfig.Tissue;

% Region role meanings:
%   signal      = plausible tissue signal regions used for signal-vs-artifact tiering
%   artifact    = artifact-prone regions used for signal-vs-artifact tiering
%   diagnostic  = useful to report, but not included in artifact union
%
% WM and NotGM are diagnostic and do not enter artifact dominance.

TissueConfig.RegionSpec = {
    'GM',             'signal',     'GM_mask.nii',             'GM_prob.nii';
    'GMWMlenient',    'signal',     'GMWMlenient_mask.nii',    'GMWMlenient_prob.nii';
    'WM',             'diagnostic', 'WM_mask.nii',             'WM_prob.nii';
    'CSF',            'artifact',   'CSF_mask.nii',            'CSF_prob.nii';
    'Edge',           'artifact',   'Edge_mask.nii',           'Edge_prob.nii';
    'Susceptibility', 'artifact',   'Susceptibility_mask.nii', 'Susceptibility_prob.nii';
    'Subepe',         'artifact',   'Subepe_mask.nii',         'Subepe_prob.nii';
    'OutbrainOnly',   'artifact',   'OutbrainOnly_mask.nii',   'OutbrainOnly_prob.nii';
    'NotGM',          'diagnostic', 'NotGM_mask.nii',          'NotGM_prob.nii';
};

TissueConfig = merge_COMPASS_config(TissueConfig, configOverride);

% ------------------------------------------------------------
% Load masks and build signal/artifact unions
% ------------------------------------------------------------

TissueMasks = build_tissue_masks( ...
    TissueConfig.RegionSpec, ...
    mask_dir, ...
    size(ic_data(:,:,:,1)), ...
    func_mask ...
);

% ------------------------------------------------------------
% Compute raw tissue overlays
%
% This section computes general-purpose intermediate objects:
%   - per-region energy overlays
%   - per-region activation overlays
%   - signal/artifact union energy
%   - signal/artifact union activation
%
% Feature definitions later should use these objects, rather than
% recomputing mask overlaps from scratch.
% ------------------------------------------------------------

TissueOverlays = compute_tissue_overlays( ...
    ic_data, ...
    func_mask, ...
    TissueMasks, ...
    TissueConfig ...
);

% ------------------------------------------------------------
% Define tissue features from raw overlays
% ------------------------------------------------------------

TissueFeatures = struct();

% Default energy features:
% Use probability-union energy. This avoids double-counting overlapping
% signal/artifact masks by using max probability across masks.
TissueFeatures.SignalEnergy = TissueOverlays.Energy.SignalProbUnion;
TissueFeatures.ArtifactEnergy = TissueOverlays.Energy.ArtifactProbUnion;

% Default activation features:
% Use binary-union activation. This directly asks:
% "Of the active voxels, what fraction is inside the signal/artifact union?"
TissueFeatures.SignalActivation = TissueOverlays.Activation.SignalBinaryUnion;
TissueFeatures.ArtifactActivation = TissueOverlays.Activation.ArtifactBinaryUnion;

% Total thresholded support is useful as a contextual feature.
TissueFeatures.TotalActivationSupport = TissueOverlays.Activation.TotalSupport;

% Replace NaNs from empty/no-active components with zero for tiering.
TissueFeatures.SignalEnergy(isnan(TissueFeatures.SignalEnergy)) = 0;
TissueFeatures.ArtifactEnergy(isnan(TissueFeatures.ArtifactEnergy)) = 0;
TissueFeatures.SignalActivation(isnan(TissueFeatures.SignalActivation)) = 0;
TissueFeatures.ArtifactActivation(isnan(TissueFeatures.ArtifactActivation)) = 0;
TissueFeatures.TotalActivationSupport(isnan(TissueFeatures.TotalActivationSupport)) = 0;

clip01 = @(x) min(max(x,0),1);
eps0 = 1e-12;

TissueFeatures.SignalEnergy = clip01(TissueFeatures.SignalEnergy);
TissueFeatures.ArtifactEnergy = clip01(TissueFeatures.ArtifactEnergy);
TissueFeatures.SignalActivation = clip01(TissueFeatures.SignalActivation);
TissueFeatures.ArtifactActivation = clip01(TissueFeatures.ArtifactActivation);
TissueFeatures.TotalActivationSupport = clip01(TissueFeatures.TotalActivationSupport);

TissueFeatures.EnergySignalFrac = TissueFeatures.SignalEnergy ./ ...
    (TissueFeatures.SignalEnergy + TissueFeatures.ArtifactEnergy + eps0);

TissueFeatures.ActivationSignalFrac = TissueFeatures.SignalActivation ./ ...
    (TissueFeatures.SignalActivation + TissueFeatures.ArtifactActivation + eps0);

TissueFeatures.ArtifactEnergyFrac = TissueFeatures.ArtifactEnergy ./ ...
    (TissueFeatures.SignalEnergy + TissueFeatures.ArtifactEnergy + eps0);

TissueFeatures.ArtifactActivationFrac = TissueFeatures.ArtifactActivation ./ ...
    (TissueFeatures.SignalActivation + TissueFeatures.ArtifactActivation + eps0);

% ------------------------------------------------------------
% Build tissue tiers
% ------------------------------------------------------------

[T_tissue, TissueTiers] = build_tissue_tiers(TissueFeatures, TissueConfig);

% ------------------------------------------------------------
% Store outputs in one namespace
% ------------------------------------------------------------

TissueEval = struct();

TissueEval.Config = TissueConfig;
TissueEval.Masks = TissueMasks;
TissueEval.Overlays = TissueOverlays;
TissueEval.Features = TissueFeatures;
TissueEval.Tiers = TissueTiers;
TissueEval.Tables.TissueTier = T_tissue;

fprintf('\nTop 30 components by tissue tier:\n');
disp(T_tissue(1:min(30,height(T_tissue)), :));

fprintf('\nTissue tier counts:\n');
disp(groupcounts(T_tissue, 'TissueTier'));

fprintf('\nTissue evaluation complete.\n');

end

% ============================================================
% Local functions
% ============================================================

function TissueMasks = build_tissue_masks(region_spec, mask_dir, vol_dims, func_mask)

    func_mask = logical(func_mask > 0);

    if ~isequal(size(func_mask), vol_dims)
        error('func_mask dimensions do not match ic_data spatial dimensions.');
    end

    n_regions = size(region_spec, 1);

    labels = string(region_spec(:,1));
    roles = string(region_spec(:,2));
    binary_files = string(region_spec(:,3));
    prob_files = string(region_spec(:,4));

    binary_masks = false([vol_dims, n_regions]);
    prob_maps = zeros([vol_dims, n_regions]);

    bin_loaded = false(n_regions,1);
    prob_loaded = false(n_regions,1);

    bin_paths = strings(n_regions,1);
    prob_paths = strings(n_regions,1);

    fprintf('\nLoading tissue masks from:\n%s\n', mask_dir);

    for r = 1:n_regions

        bin_request = fullfile(mask_dir, char(binary_files(r)));
        bin_path = resolve_nifti_path_local(bin_request);

        if ~isempty(bin_path)
            tmp = double(niftiread(bin_path));
            tmp = squeeze(tmp);

            if ~isequal(size(tmp), vol_dims)
                error('Binary mask dimension mismatch for %s', char(binary_files(r)));
            end

            binary_masks(:,:,:,r) = tmp > 0;
            bin_loaded(r) = true;
            bin_paths(r) = string(bin_path);

            fprintf('  [bin]  loaded: %s\n', bin_path);
        else
            warning('Binary mask not found: %s', bin_request);
        end

        prob_request = fullfile(mask_dir, char(prob_files(r)));
        prob_path = resolve_nifti_path_local(prob_request);

        if ~isempty(prob_path)
            tmp = double(niftiread(prob_path));
            tmp = squeeze(tmp);

            if ~isequal(size(tmp), vol_dims)
                error('Probability mask dimension mismatch for %s', char(prob_files(r)));
            end

            prob_maps(:,:,:,r) = tmp;
            prob_loaded(r) = true;
            prob_paths(r) = string(prob_path);

            fprintf('  [prob] loaded: %s\n', prob_path);
        else
            warning('Probability mask not found: %s', prob_request);
        end

        if ~bin_loaded(r) && prob_loaded(r)
            binary_masks(:,:,:,r) = prob_maps(:,:,:,r) > 0;
            bin_loaded(r) = true;
            bin_paths(r) = "derived_from_probability_map_prob_gt_0";

            fprintf('  [bin]  derived from probability map for region: %s\n', labels(r));
        end
    end

    signal_idx = roles == "signal";
    artifact_idx = roles == "artifact";
    diagnostic_idx = roles == "diagnostic";

    signal_binary_union = any(binary_masks(:,:,:,signal_idx), 4) & func_mask;
    artifact_binary_union = any(binary_masks(:,:,:,artifact_idx), 4) & func_mask;
    diagnostic_binary_union = any(binary_masks(:,:,:,diagnostic_idx), 4) & func_mask;

    if any(signal_idx)
        signal_prob_union = max(prob_maps(:,:,:,signal_idx), [], 4);
    else
        signal_prob_union = zeros(vol_dims);
    end

    if any(artifact_idx)
        artifact_prob_union = max(prob_maps(:,:,:,artifact_idx), [], 4);
    else
        artifact_prob_union = zeros(vol_dims);
    end

    if any(diagnostic_idx)
        diagnostic_prob_union = max(prob_maps(:,:,:,diagnostic_idx), [], 4);
    else
        diagnostic_prob_union = zeros(vol_dims);
    end

    signal_prob_union = signal_prob_union .* double(func_mask);
    artifact_prob_union = artifact_prob_union .* double(func_mask);
    diagnostic_prob_union = diagnostic_prob_union .* double(func_mask);

    mask_voxels = zeros(n_regions,1);
    mask_overlap_func = zeros(n_regions,1);
    prob_nonzero_voxels = zeros(n_regions,1);
    prob_overlap_func = zeros(n_regions,1);

    for r = 1:n_regions
        bin_r = binary_masks(:,:,:,r);
        prob_r = prob_maps(:,:,:,r);

        mask_voxels(r) = nnz(bin_r);
        mask_overlap_func(r) = nnz(bin_r & func_mask);

        prob_nonzero_voxels(r) = nnz(prob_r > 0);
        prob_overlap_func(r) = nnz((prob_r > 0) & func_mask);
    end

    signal_artifact_overlap = nnz(signal_binary_union & artifact_binary_union);

    RegionTable = table( ...
        (1:n_regions)', ...
        labels(:), ...
        roles(:), ...
        binary_files(:), ...
        prob_files(:), ...
        bin_loaded(:), ...
        prob_loaded(:), ...
        mask_voxels(:), ...
        mask_overlap_func(:), ...
        prob_nonzero_voxels(:), ...
        prob_overlap_func(:), ...
        'VariableNames', { ...
            'RegionIndex', ...
            'Label', ...
            'Role', ...
            'BinaryFile', ...
            'ProbFile', ...
            'BinaryLoaded', ...
            'ProbLoaded', ...
            'BinaryVoxelCount', ...
            'BinaryFuncOverlap', ...
            'ProbNonzeroVoxelCount', ...
            'ProbFuncOverlap' ...
        } ...
    );

    fprintf('\nRegion table:\n');
    disp(RegionTable);

    fprintf('\nUnion mask diagnostics:\n');
    fprintf('Functional mask voxels:          %d\n', nnz(func_mask));
    fprintf('Signal union voxels:             %d\n', nnz(signal_binary_union));
    fprintf('Artifact union voxels:           %d\n', nnz(artifact_binary_union));
    fprintf('Diagnostic union voxels:         %d\n', nnz(diagnostic_binary_union));
    fprintf('Signal-artifact overlap voxels:  %d\n', signal_artifact_overlap);
    fprintf('Overlap / signal union:          %.6f\n', signal_artifact_overlap / max(nnz(signal_binary_union),1));
    fprintf('Overlap / artifact union:        %.6f\n', signal_artifact_overlap / max(nnz(artifact_binary_union),1));

    TissueMasks = struct();

    TissueMasks.RegionTable = RegionTable;

    TissueMasks.Labels = labels;
    TissueMasks.Roles = roles;

    TissueMasks.Binary = binary_masks;
    TissueMasks.Prob = prob_maps;

    TissueMasks.Index.Signal = signal_idx;
    TissueMasks.Index.Artifact = artifact_idx;
    TissueMasks.Index.Diagnostic = diagnostic_idx;

    TissueMasks.Union.SignalBinary = signal_binary_union;
    TissueMasks.Union.ArtifactBinary = artifact_binary_union;
    TissueMasks.Union.DiagnosticBinary = diagnostic_binary_union;

    TissueMasks.Union.SignalProb = signal_prob_union;
    TissueMasks.Union.ArtifactProb = artifact_prob_union;
    TissueMasks.Union.DiagnosticProb = diagnostic_prob_union;

    TissueMasks.Diagnostics.MaskVoxelCount = mask_voxels;
    TissueMasks.Diagnostics.MaskFuncOverlap = mask_overlap_func;
    TissueMasks.Diagnostics.ProbNonzeroVoxelCount = prob_nonzero_voxels;
    TissueMasks.Diagnostics.ProbFuncOverlap = prob_overlap_func;
    TissueMasks.Diagnostics.SignalArtifactOverlap = signal_artifact_overlap;
    TissueMasks.Diagnostics.SignalArtifactOverlapFracSignal = ...
        signal_artifact_overlap / max(nnz(signal_binary_union),1);
    TissueMasks.Diagnostics.SignalArtifactOverlapFracArtifact = ...
        signal_artifact_overlap / max(nnz(artifact_binary_union),1);

    TissueMasks.Loaded.Binary = bin_loaded;
    TissueMasks.Loaded.Prob = prob_loaded;
    TissueMasks.Paths.Binary = bin_paths;
    TissueMasks.Paths.Prob = prob_paths;

end

function TissueOverlays = compute_tissue_overlays(ic_data, func_mask, TissueMasks, TissueConfig)

    func_mask = logical(func_mask > 0);

    [~, ~, ~, n_comps] = size(ic_data);
    n_regions = numel(TissueMasks.Labels);
    n_func_vox = nnz(func_mask);

    z_thresh = TissueConfig.z_thresh;
    use_abs_activation = TissueConfig.use_abs_activation;
    use_abs_energy = TissueConfig.use_abs_energy;

    eps_val = 1e-12;

    Energy_ByRegionBinary = zeros(n_comps, n_regions);
    Energy_ByRegionProb = zeros(n_comps, n_regions);

    Activation_ByRegionBinary = zeros(n_comps, n_regions);
    Activation_ByRegionProb = zeros(n_comps, n_regions);

    Energy_SignalBinaryUnion = zeros(n_comps,1);
    Energy_ArtifactBinaryUnion = zeros(n_comps,1);
    Energy_DiagnosticBinaryUnion = zeros(n_comps,1);

    Energy_SignalProbUnion = zeros(n_comps,1);
    Energy_ArtifactProbUnion = zeros(n_comps,1);
    Energy_DiagnosticProbUnion = zeros(n_comps,1);

    Activation_SignalBinaryUnion = zeros(n_comps,1);
    Activation_ArtifactBinaryUnion = zeros(n_comps,1);
    Activation_DiagnosticBinaryUnion = zeros(n_comps,1);

    Activation_SignalProbUnion = zeros(n_comps,1);
    Activation_ArtifactProbUnion = zeros(n_comps,1);
    Activation_DiagnosticProbUnion = zeros(n_comps,1);

    TotalActivationSupport = zeros(n_comps,1);
    ActiveVoxelCount = zeros(n_comps,1);

    SpatialMean = zeros(n_comps,1);
    SpatialStd = zeros(n_comps,1);

    fprintf('\nComputing tissue overlays for %d components...\n', n_comps);

    for ic = 1:n_comps

        vol = double(ic_data(:,:,:,ic));
        vox = vol(func_mask);

        mu = mean(vox);
        sig = std(vox);

        SpatialMean(ic) = mu;
        SpatialStd(ic) = sig;

        if sig < eps_val
            Energy_ByRegionBinary(ic,:) = NaN;
            Energy_ByRegionProb(ic,:) = NaN;
            Activation_ByRegionBinary(ic,:) = NaN;
            Activation_ByRegionProb(ic,:) = NaN;
            continue;
        end

        zvol = zeros(size(vol));
        zvol(func_mask) = (vox - mu) ./ (sig + eps_val);

        if use_abs_energy
            energy_vol = abs(zvol);
        else
            energy_vol = max(zvol, 0);
        end

        total_energy = sum(energy_vol(func_mask), 'omitnan') + eps_val;

        for r = 1:n_regions
            bin_r = TissueMasks.Binary(:,:,:,r);
            prob_r = TissueMasks.Prob(:,:,:,r);

            Energy_ByRegionBinary(ic,r) = ...
                sum(energy_vol(bin_r & func_mask), 'omitnan') / total_energy;

            Energy_ByRegionProb(ic,r) = ...
                sum(energy_vol(func_mask) .* prob_r(func_mask), 'omitnan') / total_energy;
        end

        Energy_SignalBinaryUnion(ic) = ...
            sum(energy_vol(TissueMasks.Union.SignalBinary), 'omitnan') / total_energy;

        Energy_ArtifactBinaryUnion(ic) = ...
            sum(energy_vol(TissueMasks.Union.ArtifactBinary), 'omitnan') / total_energy;

        Energy_DiagnosticBinaryUnion(ic) = ...
            sum(energy_vol(TissueMasks.Union.DiagnosticBinary), 'omitnan') / total_energy;

        Energy_SignalProbUnion(ic) = ...
            sum(energy_vol(func_mask) .* TissueMasks.Union.SignalProb(func_mask), 'omitnan') / total_energy;

        Energy_ArtifactProbUnion(ic) = ...
            sum(energy_vol(func_mask) .* TissueMasks.Union.ArtifactProb(func_mask), 'omitnan') / total_energy;

        Energy_DiagnosticProbUnion(ic) = ...
            sum(energy_vol(func_mask) .* TissueMasks.Union.DiagnosticProb(func_mask), 'omitnan') / total_energy;

        if use_abs_activation
            active = abs(zvol) >= z_thresh & func_mask;
        else
            active = zvol >= z_thresh & func_mask;
        end

        n_active = nnz(active);
        ActiveVoxelCount(ic) = n_active;
        TotalActivationSupport(ic) = n_active / n_func_vox;

        if n_active == 0
            Activation_ByRegionBinary(ic,:) = NaN;
            Activation_ByRegionProb(ic,:) = NaN;

            Activation_SignalBinaryUnion(ic) = NaN;
            Activation_ArtifactBinaryUnion(ic) = NaN;
            Activation_DiagnosticBinaryUnion(ic) = NaN;

            Activation_SignalProbUnion(ic) = NaN;
            Activation_ArtifactProbUnion(ic) = NaN;
            Activation_DiagnosticProbUnion(ic) = NaN;

            continue;
        end

        for r = 1:n_regions
            bin_r = TissueMasks.Binary(:,:,:,r);
            prob_r = TissueMasks.Prob(:,:,:,r);

            Activation_ByRegionBinary(ic,r) = nnz(active & bin_r) / n_active;
            Activation_ByRegionProb(ic,r) = sum(prob_r(active), 'omitnan') / n_active;
        end

        Activation_SignalBinaryUnion(ic) = ...
            nnz(active & TissueMasks.Union.SignalBinary) / n_active;

        Activation_ArtifactBinaryUnion(ic) = ...
            nnz(active & TissueMasks.Union.ArtifactBinary) / n_active;

        Activation_DiagnosticBinaryUnion(ic) = ...
            nnz(active & TissueMasks.Union.DiagnosticBinary) / n_active;

        Activation_SignalProbUnion(ic) = ...
            sum(TissueMasks.Union.SignalProb(active), 'omitnan') / n_active;

        Activation_ArtifactProbUnion(ic) = ...
            sum(TissueMasks.Union.ArtifactProb(active), 'omitnan') / n_active;

        Activation_DiagnosticProbUnion(ic) = ...
            sum(TissueMasks.Union.DiagnosticProb(active), 'omitnan') / n_active;

        if mod(ic, 10) == 0
            fprintf('  %d / %d done\n', ic, n_comps);
        end
    end

    TissueOverlays = struct();

    TissueOverlays.Energy.ByRegionBinary = Energy_ByRegionBinary;
    TissueOverlays.Energy.ByRegionProb = Energy_ByRegionProb;

    TissueOverlays.Energy.SignalBinaryUnion = Energy_SignalBinaryUnion;
    TissueOverlays.Energy.ArtifactBinaryUnion = Energy_ArtifactBinaryUnion;
    TissueOverlays.Energy.DiagnosticBinaryUnion = Energy_DiagnosticBinaryUnion;

    TissueOverlays.Energy.SignalProbUnion = Energy_SignalProbUnion;
    TissueOverlays.Energy.ArtifactProbUnion = Energy_ArtifactProbUnion;
    TissueOverlays.Energy.DiagnosticProbUnion = Energy_DiagnosticProbUnion;

    TissueOverlays.Activation.ByRegionBinary = Activation_ByRegionBinary;
    TissueOverlays.Activation.ByRegionProb = Activation_ByRegionProb;

    TissueOverlays.Activation.SignalBinaryUnion = Activation_SignalBinaryUnion;
    TissueOverlays.Activation.ArtifactBinaryUnion = Activation_ArtifactBinaryUnion;
    TissueOverlays.Activation.DiagnosticBinaryUnion = Activation_DiagnosticBinaryUnion;

    TissueOverlays.Activation.SignalProbUnion = Activation_SignalProbUnion;
    TissueOverlays.Activation.ArtifactProbUnion = Activation_ArtifactProbUnion;
    TissueOverlays.Activation.DiagnosticProbUnion = Activation_DiagnosticProbUnion;

    TissueOverlays.Activation.TotalSupport = TotalActivationSupport;
    TissueOverlays.Activation.ActiveVoxelCount = ActiveVoxelCount;

    TissueOverlays.Diagnostics.SpatialMean = SpatialMean;
    TissueOverlays.Diagnostics.SpatialStd = SpatialStd;

    fprintf('\nFinal tissue overlay diagnostics:\n');
    fprintf('  Max signal binary activation union:   %.6f\n', max(Activation_SignalBinaryUnion, [], 'omitnan'));
    fprintf('  Max artifact binary activation union: %.6f\n', max(Activation_ArtifactBinaryUnion, [], 'omitnan'));
    fprintf('  Components with signal activation > 0:   %d / %d\n', nnz(Activation_SignalBinaryUnion > 0), n_comps);
    fprintf('  Components with artifact activation > 0: %d / %d\n', nnz(Activation_ArtifactBinaryUnion > 0), n_comps);

end

function [T_tissue, TissueTiers] = build_tissue_tiers(TissueFeatures, TissueConfig)

    eps0 = 1e-12;

    if isfield(TissueConfig, 'artifact_dominance_thresh')
        artifact_dominance_thresh = TissueConfig.artifact_dominance_thresh;
    else
        artifact_dominance_thresh = 0.60;
    end

    SignalEnergy = TissueFeatures.SignalEnergy;
    ArtifactEnergy = TissueFeatures.ArtifactEnergy;

    SignalActivation = TissueFeatures.SignalActivation;
    ArtifactActivation = TissueFeatures.ArtifactActivation;

    EnergySignalFrac = SignalEnergy ./ ...
        (SignalEnergy + ArtifactEnergy + eps0);

    ActivationSignalFrac = SignalActivation ./ ...
        (SignalActivation + ArtifactActivation + eps0);

    ArtifactEnergyFrac = ArtifactEnergy ./ ...
        (SignalEnergy + ArtifactEnergy + eps0);

    ArtifactActivationFrac = ArtifactActivation ./ ...
        (SignalActivation + ArtifactActivation + eps0);

    % Direct signal-vs-artifact comparison.
    % These do not require 55% dominance anymore.
    SignalEnergyGreater = SignalEnergy > ArtifactEnergy;
    SignalActivationGreater = SignalActivation > ArtifactActivation;

    % Hard tissue/artifact concern.
    % Tier 4 is now reserved for strong artifact dominance.
    HardArtifactTissue = ...
        ArtifactEnergyFrac >= artifact_dominance_thresh | ...
        ArtifactActivationFrac >= artifact_dominance_thresh;

    nIC = numel(SignalEnergy);

    % Default to Tier 3: mixed tissue support without strong artifact dominance.
    TissueTier = 3 * ones(nIC, 1);

    % Tier 4 first: hard artifact dominance overrides other logic.
    TissueTier(HardArtifactTissue) = 4;

    % Tier 1: signal greater than artifact in both energy and activation.
    TissueTier(~HardArtifactTissue & ...
               SignalEnergyGreater & ...
               SignalActivationGreater) = 1;

    % Tier 2: signal greater than artifact in exactly one view.
    TissueTier(~HardArtifactTissue & ...
               xor(SignalEnergyGreater, SignalActivationGreater)) = 2;

    % Tier 3 remains:
    % neither signal energy nor signal activation greater,
    % but artifact fraction is not >= artifact_dominance_thresh.

    TissueTierLabel = strings(nIC, 1);

    TissueTierLabel(TissueTier == 1) = ...
        "signal energy and activation greater than artifact";

    TissueTierLabel(TissueTier == 2) = ...
        "signal greater than artifact in energy or activation only";

    TissueTierLabel(TissueTier == 3) = ...
        "mixed tissue support without strong artifact dominance";

    TissueTierLabel(TissueTier == 4) = ...
        "strong artifact-dominant tissue support";

    T_tissue = table( ...
        (1:nIC)', ...
        TissueTier(:), ...
        TissueTierLabel(:), ...
        SignalEnergy(:), ...
        ArtifactEnergy(:), ...
        SignalActivation(:), ...
        ArtifactActivation(:), ...
        EnergySignalFrac(:), ...
        ActivationSignalFrac(:), ...
        ArtifactEnergyFrac(:), ...
        ArtifactActivationFrac(:), ...
        TissueFeatures.TotalActivationSupport(:), ...
        SignalEnergyGreater(:), ...
        SignalActivationGreater(:), ...
        HardArtifactTissue(:), ...
        'VariableNames', { ...
            'IC', ...
            'TissueTier', ...
            'TissueTierLabel', ...
            'SignalEnergy', ...
            'ArtifactEnergy', ...
            'SignalActivation', ...
            'ArtifactActivation', ...
            'EnergySignalFrac', ...
            'ActivationSignalFrac', ...
            'ArtifactEnergyFrac', ...
            'ArtifactActivationFrac', ...
            'TotalActivationSupport', ...
            'SignalEnergyGreater', ...
            'SignalActivationGreater', ...
            'HardArtifactTissue' ...
        } ...
    );

    T_tissue = sortrows(T_tissue, ...
        {'TissueTier', 'EnergySignalFrac', 'ActivationSignalFrac'}, ...
        {'ascend', 'descend', 'descend'});

    TissueTiers = struct();

    TissueTiers.Tier = TissueTier;
    TissueTiers.Label = TissueTierLabel;

    TissueTiers.SignalEnergyGreater = SignalEnergyGreater;
    TissueTiers.SignalActivationGreater = SignalActivationGreater;
    TissueTiers.HardArtifactTissue = HardArtifactTissue;

    TissueTiers.EnergySignalFrac = EnergySignalFrac;
    TissueTiers.ActivationSignalFrac = ActivationSignalFrac;
    TissueTiers.ArtifactEnergyFrac = ArtifactEnergyFrac;
    TissueTiers.ArtifactActivationFrac = ArtifactActivationFrac;

    TissueTiers.artifact_dominance_thresh = artifact_dominance_thresh;

end

function resolved_path = resolve_nifti_path_local(requested_path)

    resolved_path = '';

    if exist(requested_path, 'file')
        resolved_path = requested_path;
        return;
    end

    if endsWith(requested_path, '.nii', 'IgnoreCase', true)
        candidate = [requested_path, '.gz'];

        if exist(candidate, 'file')
            resolved_path = candidate;
            return;
        end
    end

    if endsWith(requested_path, '.nii.gz', 'IgnoreCase', true)
        candidate = erase(requested_path, '.gz');

        if exist(candidate, 'file')
            resolved_path = candidate;
            return;
        end
    end

end
