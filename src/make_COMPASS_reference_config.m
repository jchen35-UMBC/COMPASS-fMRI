function C = make_COMPASS_reference_config()
%MAKE_COMPASS_REFERENCE_CONFIG Authoritative COMPASS reference settings.
% These values define the current reference configuration. Results saved
% under an earlier schema must be regenerated or explicitly reclassified.
% Dataset-specific paths and TR values remain outside this object because
% they are inputs rather than characterization policy.

C = struct();
C.SchemaVersion = "COMPASS-reference-v4";

C.Tissue = struct( ...
    'z_thresh', 1.96, ...
    'use_abs_activation', true, ...
    'use_abs_energy', true, ...
    'artifact_dominance_thresh', 0.60);

C.Spatial = struct();
C.Spatial.z_thresh = 1.96;
C.Spatial.use_abs_activation = true;
C.Spatial.voxel_size_mm = 3;
C.Spatial.small_cluster_voxel_thresh = 20;
C.Spatial.small_cluster_active_fraction = 0.01;
C.Spatial.tiny_cluster_voxel_thresh = 5;
C.Spatial.store_active_maps = false;
C.Spatial.store_label_maps = false;
C.Spatial.focal_support_thresh = 0.010;
C.Spatial.low_support_thresh = 0.005;
C.Spatial.severe_low_support_thresh = 0.003;
C.Spatial.adequate_top2_mass_frac = 0.70;
C.Spatial.adequate_largest_mass_frac = 0.50;
C.Spatial.strong_largest_mass_frac = 0.80;
C.Spatial.strong_top2_mass_frac = 0.90;
C.Spatial.strong_second_to_first_ratio = 0.33;
C.Spatial.high_small_cluster_mass_frac = 0.30;
C.Spatial.severe_small_cluster_mass_frac = 0.45;
C.Spatial.high_small_cluster_voxel_frac = 0.30;
C.Spatial.severe_small_cluster_voxel_frac = 0.45;
% Energy-weighted fragmentation criteria. EffectiveClusterCount is the
% inverse-Simpson effective number of connected clusters, computed from
% cluster mass fractions. MaterialClusterCount is descriptive and counts
% clusters that each contain at least 5% of suprathreshold component mass.
C.Spatial.material_cluster_mass_frac_thresh = 0.05;
C.Spatial.strong_core_effective_cluster_max = 2.5;
C.Spatial.distributed_effective_cluster_thresh = 3.5;
C.Spatial.severe_distributed_effective_cluster_thresh = 5.5;
C.Spatial.severe_distributed_residual_mass_frac = 0.50;
C.Spatial.many_clusters_thresh = 30;
C.Spatial.severe_clusters_thresh = 50;
C.Spatial.low_median_cluster_size = 10;
C.Spatial.high_gradient_percentile = 80;
C.Spatial.severe_gradient_percentile = 90;
% Descriptive-profile cutoffs. These do not directly set SpatialTier.
C.Spatial.profile_focal_max = 0.020;
C.Spatial.profile_moderate_extent_max = 0.080;
C.Spatial.profile_two_core_top2_min = 0.85;
C.Spatial.profile_two_core_balance_min = 0.25;
C.Spatial.profile_one_core_min = 0.70;
C.Spatial.profile_top2_dominated_min = 0.70;

C.Temporal = struct();
C.Temporal.low_band = [0.01 0.08];
C.Temporal.mid_band = [0.08 0.15];
C.Temporal.broad_band = [0.01 0.15];
C.Temporal.min_band_bins = 3;
C.Temporal.nyquist_warning_margin_hz = 0.015;
C.Temporal.min_high_band_width_hz = 0.03;
C.Temporal.min_timepoints = 20;
C.Temporal.spike_z_thresh_3 = 3;
C.Temporal.spike_z_thresh_4 = 4;
C.Temporal.derivative_spike_z_thresh_3 = 3;
C.Temporal.derivative_spike_z_thresh_4 = 4;
C.Temporal.spike_frac_concern = 0.05;
C.Temporal.spike_frac_severe = 0.10;
C.Temporal.spike_frac_z4_concern = 0.02;
C.Temporal.spike_frac_z4_severe = 0.05;
C.Temporal.derivative_spike_frac_concern = 0.05;
C.Temporal.derivative_spike_frac_severe = 0.10;
C.Temporal.max_abs_z_severe = 8;
C.Temporal.max_abs_derivative_z_severe = 8;
C.Temporal.excess_kurtosis_concern = 3;
C.Temporal.excess_kurtosis_severe = 6;
C.Temporal.low_lag1_autocorr_thresh = 0.05;
C.Temporal.extreme_lag1_autocorr_thresh = 0.98;
C.Temporal.high_spectral_centroid_percentile = 80;
C.Temporal.high_spectral_entropy_percentile = 80;

C.Anatomy = struct();
C.Anatomy.z_thresh = 1.96;
C.Anatomy.use_abs_activation = true;
C.Anatomy.energy_transform = 'abs';
C.Anatomy.min_allen_domain_coverage_activation = 0.10;
C.Anatomy.min_allen_domain_coverage_energy = 0.10;
C.Anatomy.include_brainstem_in_allen_subcortical = false;
C.Anatomy.posterior_fossa_y_thresh = -25;
C.Anatomy.posterior_fossa_z_thresh = -15;
C.Anatomy.inferior_z_thresh = -20;
C.Anatomy.deep_inferior_z_thresh = -30;
C.Anatomy.midline_abs_x_thresh = 10;
C.Anatomy.left_x_thresh = -5;
C.Anatomy.right_x_thresh = 5;
C.Anatomy.brainstem_abs_x_max = 15;
C.Anatomy.brainstem_y_range = [-60 -20];
C.Anatomy.brainstem_z_range = [-55 5];
C.Anatomy.tiny_support_thresh = 0.010;
C.Anatomy.focal_support_thresh = 0.020;
C.Anatomy.posterior_fossa_review_frac = 0.50;
C.Anatomy.inferior_focal_frac = 0.50;
C.Anatomy.ventricle_review_frac = 0.25;
C.Anatomy.brainstem_prob_review_frac = 0.25;
C.Anatomy.brainstem_coord_review_frac = 0.50;
C.Anatomy.cerebellum_prob_review_frac = 0.25;
C.Anatomy.cortex_dominant_energy_frac = 0.40;
C.Anatomy.cortex_dominant_activation_frac = 0.40;
C.Anatomy.subcortical_dominant_energy_frac = 0.40;
C.Anatomy.white_matter_overlap_energy_frac = 0.30;
C.Anatomy.cortical_mixed_energy_frac = 0.30;
C.Anatomy.subcortical_mixed_energy_frac = 0.20;
C.Anatomy.posterior_fossa_profile_energy_frac = 0.50;
C.Anatomy.inferior_profile_energy_frac = 0.50;
C.Anatomy.strong_laterality_abs_thresh = 0.75;
C.Anatomy.min_yeo_coverage_activation = 0.10;
C.Anatomy.min_yeo_coverage_energy = 0.10;

C.Priority = struct();
C.Priority.favorable_tier_max = 2;
C.Priority.moderate_tier = 3;
C.Priority.severe_tier_min = 4;
C.Priority.cortical_overlap_min = 0.40;
C.Priority.yeo_strong_min = 0.25;
C.Priority.yeo_minimum_min = 0.10;
C.Priority.cortical_ventricle_max_exclusive = 0.25;
C.Priority.subcortical_candidate_min = 0.40;
C.Priority.cerebellar_candidate_min = 0.40;
C.Priority.brainstem_candidate_min = 0.30;
C.Priority.white_matter_mild_concern_min = 0.30;
C.Priority.special_domain_max_tier = 3;
C.Priority.class_A_required_mild_concerns = 0;
C.Priority.class_B_max_tier = 3;
C.Priority.class_B_max_mild_concerns = 2;

C.Domain = struct();
C.Domain.minEnergyDomainCoverage = 0.25;
C.Domain.minActivationDomainCoverage = 0.25;
C.Domain.expandedMinDomainCoverage = 0.25;
C.Domain.maxAllowedTier = 3;
C.Domain.maxVentricleEnergy = 0.25;
C.Domain.excludeHardAnatomyInExpanded = true;
end
