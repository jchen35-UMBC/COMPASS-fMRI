function R = reclassify_COMPASS_result(R, config_override)
%RECLASSIFY_COMPASS_RESULT Reapply saved-feature decision rules in memory.
% This function never writes a primary COMPASS result. It is intended for
% policy sensitivity analyses whose changed fields do not require maps to
% be re-thresholded. Spatial minor-fragment statistics are recomputed from
% the saved connected-component tables before spatial tiers are rebuilt.

arguments
    R (1,1) struct
    config_override (1,1) struct = struct()
end

C = make_COMPASS_reference_config();
C = merge_COMPASS_config(C, config_override);
validate_COMPASS_config(C);

R.T_tissue = retier_tissue(R.T_tissue, C.Tissue);
R.TissueEval.Config = merge_saved_config(R.TissueEval.Config, C.Tissue);
R.TissueEval.Tables.TissueTier = R.T_tissue;
R.TissueEval.Tiers.Tier = by_ic(R.T_tissue, 'TissueTier');
R.TissueEval.Tiers.Label = by_ic(R.T_tissue, 'TissueTierLabel');

R.T_spatial = retier_spatial(R, C.Spatial);
R.SpatialEval.Config = merge_saved_config(R.SpatialEval.Config, C.Spatial);
R.SpatialEval.Tables.SpatialTier = R.T_spatial;
R.SpatialEval.Features = R.T_spatial;
R.SpatialEval.Tiers.Tier = by_ic(R.T_spatial, 'SpatialTier');
R.SpatialEval.Tiers.Label = by_ic(R.T_spatial, 'SpatialTierLabel');
spatial_flag_names = { ...
    'StrongOneCore','StrongTwoCore','StrongCore', ...
    'AdequateOneCore','AdequateTwoCore','AdequateCore', ...
    'SmallClusterConcern','SevereSmallClusterConcern', ...
    'ManyClustersConcern','SevereManyClustersConcern', ...
    'SatelliteFragmentConcern','SevereSatelliteFragmentConcern', ...
    'DistributedFragmentConcern','SevereDistributedFragmentConcern', ...
    'HighGradientConcern','SevereGradientConcern', ...
    'ModerateMorphologyConcern','SevereMorphologyConcern', ...
    'FocalSupportFlag','LowSupportFlag', ...
    'SevereLowSupportFlag','TinyFocalFlag','SevereTinyFocalFlag'};
for spatial_flag_index = 1:numel(spatial_flag_names)
    spatial_flag_name = spatial_flag_names{spatial_flag_index};
    R.SpatialEval.Tiers.Flags.(spatial_flag_name) = ...
        by_ic(R.T_spatial, spatial_flag_name);
end
R.SpatialEval.Tiers.Thresholds.MaterialClusterMassFrac = ...
    C.Spatial.material_cluster_mass_frac_thresh;
R.SpatialEval.Tiers.Thresholds.StrongCoreEffectiveClusterMaximum = ...
    C.Spatial.strong_core_effective_cluster_max;
R.SpatialEval.Tiers.Thresholds.DistributedEffectiveClusterCount = ...
    C.Spatial.distributed_effective_cluster_thresh;
R.SpatialEval.Tiers.Thresholds.SevereDistributedEffectiveClusterCount = ...
    C.Spatial.severe_distributed_effective_cluster_thresh;
R.SpatialEval.Tiers.Thresholds.SevereDistributedResidualMassFrac = ...
    C.Spatial.severe_distributed_residual_mass_frac;

% Temporal and anatomy features are intentionally reused in this fast path.
% Configurations that change an activation z threshold must use a full
% in-memory rerun instead (run_COMPASS_threshold_sensitivity enforces this).
[R.ComponentPriority, R.ComponentPriorityTable] = ...
    classify_COMPASS_components( ...
    R.T_tissue, R.T_spatial, R.T_temporal, R.T_anatomy, C.Priority);
R.COMPASSConfig = C;
R.COMPASSConfigSchemaVersion = C.SchemaVersion;

domain_opts = C.Domain;
[R, ~] = assign_COMPASS_functional_domains(R, domain_opts);
end

function T = retier_tissue(T, C)
T = sortrows(T, 'IC');
eps0 = 1e-12;
signal_energy = double(T.SignalEnergy);
artifact_energy = double(T.ArtifactEnergy);
signal_activation = double(T.SignalActivation);
artifact_activation = double(T.ArtifactActivation);

T.EnergySignalFrac = signal_energy ./ (signal_energy + artifact_energy + eps0);
T.ActivationSignalFrac = signal_activation ./ (signal_activation + artifact_activation + eps0);
T.ArtifactEnergyFrac = artifact_energy ./ (signal_energy + artifact_energy + eps0);
T.ArtifactActivationFrac = artifact_activation ./ (signal_activation + artifact_activation + eps0);
T.SignalEnergyGreater = signal_energy > artifact_energy;
T.SignalActivationGreater = signal_activation > artifact_activation;
T.HardArtifactTissue = T.ArtifactEnergyFrac >= C.artifact_dominance_thresh | ...
    T.ArtifactActivationFrac >= C.artifact_dominance_thresh;

tier = 3 * ones(height(T),1);
tier(T.HardArtifactTissue) = 4;
tier(~T.HardArtifactTissue & T.SignalEnergyGreater & T.SignalActivationGreater) = 1;
tier(~T.HardArtifactTissue & xor(T.SignalEnergyGreater,T.SignalActivationGreater)) = 2;
label = strings(height(T),1);
label(tier==1) = "signal energy and activation greater than artifact";
label(tier==2) = "signal greater than artifact in energy or activation only";
label(tier==3) = "mixed tissue support without strong artifact dominance";
label(tier==4) = "strong artifact-dominant tissue support";
T.TissueTier = tier;
T.TissueTierLabel = label;
T = sortrows(T, {'TissueTier','EnergySignalFrac','ActivationSignalFrac'}, ...
    {'ascend','descend','descend'});
end

function T = retier_spatial(R, C)
T = sortrows(R.T_spatial, 'IC');
clusters = R.SpatialEval.Objects.Clusters.ByComponent;
if numel(clusters) ~= height(T)
    error('COMPASS:SensitivityMissingClusters', ...
        'Saved cluster tables do not align with the spatial feature table.');
end

for row = 1:height(T)
    ic = double(T.IC(row));
    Q = clusters{ic};
    threshold = max(C.small_cluster_voxel_thresh, ...
        ceil(C.small_cluster_active_fraction * double(T.ActiveVoxelCount(row))));
    T.SmallClusterThresholdUsed(row) = threshold;
    if isempty(Q)
        T.NumMinorClusters(row) = 0;
        T.NumMeaningfulClusters(row) = 0;
        T.SmallClusterMassFrac(row) = 0;
        T.SmallClusterVoxelFrac(row) = 0;
        T.TinyClusterMassFrac(row) = 0;
        T.EffectiveClusterCount(row) = 0;
        T.MaterialClusterCount(row) = 0;
    else
        minor = double(Q.VoxelCount) < threshold;
        tiny = double(Q.VoxelCount) < C.tiny_cluster_voxel_thresh;
        T.NumMinorClusters(row) = sum(minor);
        T.NumMeaningfulClusters(row) = sum(~minor);
        T.SmallClusterMassFrac(row) = sum(double(Q.MassFrac(minor)),'omitnan');
        T.SmallClusterVoxelFrac(row) = sum(double(Q.VoxelFrac(minor)),'omitnan');
        T.TinyClusterMassFrac(row) = sum(double(Q.MassFrac(tiny)),'omitnan');
        p = double(Q.MassFrac(:));
        p = p(isfinite(p) & p >= 0);
        p = p ./ max(sum(p),eps);
        T.EffectiveClusterCount(row) = 1 / max(sum(p.^2),eps);
        T.MaterialClusterCount(row) = ...
            sum(p >= C.material_cluster_mass_frac_thresh);
    end
end

small = T.SmallClusterMassFrac >= C.high_small_cluster_mass_frac | ...
    T.SmallClusterVoxelFrac >= C.high_small_cluster_voxel_frac;
severe_small = T.SmallClusterMassFrac >= C.severe_small_cluster_mass_frac | ...
    T.SmallClusterVoxelFrac >= C.severe_small_cluster_voxel_frac;
many = T.NumClusters >= C.many_clusters_thresh & ...
    T.MedianClusterSize <= C.low_median_cluster_size;
severe_many = T.NumClusters >= C.severe_clusters_thresh & ...
    T.MedianClusterSize <= C.low_median_cluster_size;
satellite = small | many;
severe_satellite = severe_small | severe_many;
distributed = T.EffectiveClusterCount >= ...
    C.distributed_effective_cluster_thresh;
severe_distributed = T.EffectiveClusterCount >= ...
    C.severe_distributed_effective_cluster_thresh & ...
    T.ResidualMassFracAfterTop2 >= ...
    C.severe_distributed_residual_mass_frac;

adequate_one = T.LargestClusterMassFrac >= C.adequate_largest_mass_frac;
adequate_two = T.Top2MassFrac >= C.adequate_top2_mass_frac;
adequate = adequate_one | adequate_two;
strong_one = T.LargestClusterMassFrac >= C.strong_largest_mass_frac;
strong_two = T.Top2MassFrac >= C.strong_top2_mass_frac & ...
    T.SecondToFirstMassRatio >= C.strong_second_to_first_ratio;
strong = strong_one | strong_two;

valid_gradient = T.ActiveGradientP95(isfinite(T.ActiveGradientP95) & T.ActiveGradientP95 > 0);
if isempty(valid_gradient)
    high_gradient_threshold = Inf;
    severe_gradient_threshold = Inf;
else
    high_gradient_threshold = prctile(valid_gradient,C.high_gradient_percentile);
    severe_gradient_threshold = prctile(valid_gradient,C.severe_gradient_percentile);
end
high_gradient = T.ActiveGradientP95 >= high_gradient_threshold;
severe_gradient = T.ActiveGradientP95 >= severe_gradient_threshold;

focal = T.TotalActivationSupport < C.focal_support_thresh;
low = T.TotalActivationSupport < C.low_support_thresh;
severe_low = T.TotalActivationSupport < C.severe_low_support_thresh;
tiny_focal = focal & adequate_one;
severe_tiny_focal = severe_low & adequate_one;
severe_morphology = severe_distributed;
moderate_morphology = distributed;

tier = 3 * ones(height(T),1);
tier(severe_morphology) = 4;
tier1 = ~severe_morphology & strong & ...
    T.EffectiveClusterCount <= C.strong_core_effective_cluster_max;
tier2 = ~severe_morphology & adequate & ...
    T.EffectiveClusterCount < C.distributed_effective_cluster_thresh;
tier(tier2) = 2;
tier(tier1) = 1;

label = strings(height(T),1);
label(tier==1) = "strongly one-core/two-core dominated";
label(tier==2) = "organized adequate one-core/two-core";
label(tier==3) = "meaningfully distributed or weakly dominated";
label(tier==4) = "severe distributed fragmentation";
core_profile = repmat("weak/distributed core",height(T),1);
core_profile(~strong & adequate) = "adequate core";
core_profile(~strong_one & strong_two) = "strong two-core";
core_profile(strong_one) = "strong one-core";

focality = repmat("broad extent",height(T),1);
focality(T.TotalActivationSupport < C.profile_moderate_extent_max) = "moderate extent";
focality(T.TotalActivationSupport < C.profile_focal_max) = "focal";
focality(low) = "low support";
focality(tiny_focal) = "tiny focal";
focality(severe_tiny_focal) = "very tiny focal";

morphology = repmat("distributed/mixed clusters",height(T),1);
morphology(high_gradient) = "high local roughness";
morphology(T.Top2MassFrac >= C.profile_top2_dominated_min) = "top-two cluster dominated";
morphology(T.LargestClusterMassFrac >= C.profile_one_core_min) = "one dominant cluster with satellites";
two_profile = T.Top2MassFrac >= C.profile_two_core_top2_min & ...
    T.SecondToFirstMassRatio >= C.profile_two_core_balance_min;
morphology(two_profile) = "two dominant clusters";
morphology(T.NumClusters==1) = "single connected cluster";
morphology(distributed) = "distributed material clusters";
morphology(severe_morphology) = "severe distributed fragmentation";

T.SpatialTier = tier;
T.SpatialTierLabel = label;
T.MorphologyProfile = morphology;
T.FocalityProfile = focality;
T.CoreStrengthProfile = core_profile;
T.StrongOneCore = strong_one;
T.StrongTwoCore = strong_two;
T.StrongCore = strong;
T.AdequateOneCore = adequate_one;
T.AdequateTwoCore = adequate_two;
T.AdequateCore = adequate;
T.SmallClusterConcern = small;
T.SevereSmallClusterConcern = severe_small;
T.ManyClustersConcern = many;
T.SevereManyClustersConcern = severe_many;
T.SatelliteFragmentConcern = satellite;
T.SevereSatelliteFragmentConcern = severe_satellite;
T.DistributedFragmentConcern = distributed;
T.SevereDistributedFragmentConcern = severe_distributed;
T.HighGradientConcern = high_gradient;
T.SevereGradientConcern = severe_gradient;
T.ModerateMorphologyConcern = moderate_morphology;
T.SevereMorphologyConcern = severe_morphology;
T.FocalSupportFlag = focal;
T.LowSupportFlag = low;
T.SevereLowSupportFlag = severe_low;
T.TinyFocalFlag = tiny_focal;
T.SevereTinyFocalFlag = severe_tiny_focal;
T = sortrows(T, {'SpatialTier','Top2MassFrac','SmallClusterMassFrac','NumClusters'}, ...
    {'ascend','descend','ascend','ascend'});
end

function C = merge_saved_config(C, override)
fields = fieldnames(override);
for k = 1:numel(fields)
    C.(fields{k}) = override.(fields{k});
end
end

function values = by_ic(T, variable)
T = sortrows(T,'IC');
values = T.(variable);
end
