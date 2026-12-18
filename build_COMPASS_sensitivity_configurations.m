function Variants = build_COMPASS_sensitivity_configurations()
%BUILD_COMPASS_SENSITIVITY_CONFIGURATIONS Prespecified OAT and bundle tests.
% Fast variants reuse saved continuous features. Full variants change the
% suprathreshold map definition and therefore require complete reruns.

reference = make_COMPASS_reference_config();
Variants = repmat(struct('Name',"",'Description',"",'ExecutionMode',"fast", ...
    'Config',reference),0,1);

Variants(end+1)=variant("reference","Reference configuration","fast",reference);

C=reference; C.Priority.cortical_overlap_min=.30;
Variants(end+1)=variant("cortex_0p30","Cortical eligibility 0.30","fast",C);
C=reference; C.Priority.cortical_overlap_min=.50;
Variants(end+1)=variant("cortex_0p50","Cortical eligibility 0.50","fast",C);

C=reference; C.Domain.minEnergyDomainCoverage=.20; C.Domain.minActivationDomainCoverage=.20; C.Domain.expandedMinDomainCoverage=.20;
Variants(end+1)=variant("domain_0p20","Allen-domain coverage 0.20","fast",C);
C=reference; C.Domain.minEnergyDomainCoverage=.35; C.Domain.minActivationDomainCoverage=.35; C.Domain.expandedMinDomainCoverage=.35;
Variants(end+1)=variant("domain_0p35","Allen-domain coverage 0.35","fast",C);

C=reference; C.Tissue.artifact_dominance_thresh=.55;
Variants(end+1)=variant("artifact_0p55","Artifact dominance 0.55","fast",C);
C=reference; C.Tissue.artifact_dominance_thresh=.65;
Variants(end+1)=variant("artifact_0p65","Artifact dominance 0.65","fast",C);

C=reference; C.Spatial.small_cluster_active_fraction=.005;
Variants(end+1)=variant("minor_frag_0p5pct","Minor fragment below 0.5% of active voxels","fast",C);
C=reference; C.Spatial.small_cluster_active_fraction=.020;
Variants(end+1)=variant("minor_frag_2pct","Minor fragment below 2% of active voxels","fast",C);

C=reference; C.Priority.cortical_ventricle_max_exclusive=.20;
Variants(end+1)=variant("ventricle_0p20","Cortical ventricle exclusion 0.20","fast",C);
C=reference; C.Priority.cortical_ventricle_max_exclusive=.30;
Variants(end+1)=variant("ventricle_0p30","Cortical ventricle exclusion 0.30","fast",C);

% Joint perturbations provide an interpretable envelope without a large,
% data-mined factorial search.
C=reference; C.Priority.cortical_overlap_min=.30; C.Domain.minEnergyDomainCoverage=.20; C.Domain.minActivationDomainCoverage=.20; C.Domain.expandedMinDomainCoverage=.20; C.Tissue.artifact_dominance_thresh=.65; C.Spatial.small_cluster_active_fraction=.005; C.Priority.cortical_ventricle_max_exclusive=.30;
Variants(end+1)=variant("lenient_bundle","Joint prespecified lenient policy","fast",C);
C=reference; C.Priority.cortical_overlap_min=.50; C.Domain.minEnergyDomainCoverage=.35; C.Domain.minActivationDomainCoverage=.35; C.Domain.expandedMinDomainCoverage=.35; C.Tissue.artifact_dominance_thresh=.55; C.Spatial.small_cluster_active_fraction=.020; C.Priority.cortical_ventricle_max_exclusive=.20;
Variants(end+1)=variant("strict_bundle","Joint prespecified strict policy","fast",C);

% Changing z alters active maps and all downstream overlaps, so these are
% deliberately marked full rather than approximated from saved tables.
C=reference; C.Tissue.z_thresh=1.64; C.Spatial.z_thresh=1.64; C.Anatomy.z_thresh=1.64;
Variants(end+1)=variant("active_z_1p64","Absolute activation z threshold 1.64","full",C);
C=reference; C.Tissue.z_thresh=2.33; C.Spatial.z_thresh=2.33; C.Anatomy.z_thresh=2.33;
Variants(end+1)=variant("active_z_2p33","Absolute activation z threshold 2.33","full",C);

for k=1:numel(Variants), validate_COMPASS_config(Variants(k).Config); end
end

function V=variant(name,description,mode,C)
V=struct('Name',string(name),'Description',string(description), ...
    'ExecutionMode',string(mode),'Config',C);
end
