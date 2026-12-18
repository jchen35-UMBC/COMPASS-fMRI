function [AnatomicalEval, T_anatomy] = evaluate_COMPASS_anatomy( ...
    ic_data, func_mask, atlasDir, headerInfo, manualMNIAffine, configOverride)
%EVALUATE_COMPASS_ANATOMY Add anatomical and functional-domain context.
%   [EVALUATION, TABLE] = EVALUATE_COMPASS_ANATOMY(IC_DATA, FUNC_MASK,
%   ATLAS_DIR, HEADER_INFO, MANUAL_AFFINE) evaluates atlas overlap and
%   coordinate-derived review flags. MANUAL_AFFINE may be empty.
%   A sixth input overrides fields in the reference anatomy configuration.

if nargin < 3 || strlength(string(atlasDir)) == 0
    atlasDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'AnatomicalAtlases');
end
if nargin < 4
    headerInfo = [];
end
if nargin < 5
    manualMNIAffine = [];
end
if nargin < 6 || isempty(configOverride)
    configOverride = struct();
end

fprintf('\n============================================================\n');
fprintf('Running anatomical and functional localization\n');
fprintf('Category: Anatomical position / functional-domain diagnostics\n');
fprintf('============================================================\n');

func_mask = logical(squeeze(func_mask));

if ndims(ic_data) ~= 4
    error('Expected ic_data to be 4D: X x Y x Z x IC.');
end

ref_size = size(func_mask);
nIC = size(ic_data, 4);

if ~isequal(size(ic_data,1), ref_size(1)) || ...
   ~isequal(size(ic_data,2), ref_size(2)) || ...
   ~isequal(size(ic_data,3), ref_size(3))
    error('func_mask dimensions do not match ic_data spatial dimensions.');
end

% ------------------------------------------------------------
% Configuration
% ------------------------------------------------------------

referenceConfig = make_COMPASS_reference_config();
AnatomicalConfig = referenceConfig.Anatomy;

AnatomicalConfig.atlas_dir = char(atlasDir);

% Harvard-Oxford probabilistic atlases, resampled to the IC grid.
AnatomicalConfig.HO_cort_prob_file = fullfile( ...
    AnatomicalConfig.atlas_dir, ...
    'HarvardOxford_cort_prob_3mm.nii.gz');

AnatomicalConfig.HO_sub_prob_file = fullfile( ...
    AnatomicalConfig.atlas_dir, ...
    'HarvardOxford_sub_prob_3mm.nii.gz');

% FSL cerebellum probabilistic atlas, resampled to the IC grid.
% This is separate from Harvard-Oxford. Harvard-Oxford subcortical has
% Harvard-Oxford subcortical includes Brain-Stem but not Cerebellum.
AnatomicalConfig.Cerebellum_prob_file = fullfile( ...
    AnatomicalConfig.atlas_dir, ...
    'Cerebellum_MNIfnirt_prob_3mm.nii.gz');

% Yeo 7-network atlas used for cortical-network context.
AnatomicalConfig.Yeo7_file_candidates = { ...
    fullfile(AnatomicalConfig.atlas_dir, 'Yeo2011_7Networks_3mm.nii.gz'), ...
    fullfile(AnatomicalConfig.atlas_dir, 'Yeo2011_7Networks_tight_3mm.nii.gz'), ...
    fullfile(AnatomicalConfig.atlas_dir, 'Yeo2011_7Networks_liberal_3mm.nii.gz') ...
};

AnatomicalConfig.Yeo7Labels = [ ...
    "Visual"; ...
    "Somatomotor"; ...
    "Dorsal Attention"; ...
    "Ventral Attention / Salience"; ...
    "Limbic"; ...
    "Frontoparietal / Control"; ...
    "Default Mode" ...
];

% Allen-style / NeuroMark-style high-model-order ICA domain taxonomy.
% These domains follow the broad ICN group naming used in Allen et al.
% They are implemented here as heuristic anatomical/functional overlap maps,
% NOT by spatial correlation with a NeuroMark template.
AnatomicalConfig.AllenDomainLabels = [ ...
    "Subcortical"; ...
    "Auditory"; ...
    "Sensorimotor"; ...
    "Visual"; ...
    "Cognitive Control"; ...
    "Default Mode"; ...
    "Cerebellar" ...
];

AnatomicalConfig.AllenDomainAbbrev = [ ...
    "SC"; ...
    "AUD"; ...
    "SM"; ...
    "VIS"; ...
    "CC"; ...
    "DM"; ...
    "CB" ...
];

% Harvard-Oxford cortical probabilistic atlas usually has 48 volumes.
% These labels match the common FSL HarvardOxford-Cortical.xml order.
% They are used only to build broad Allen-style domain masks.
AnatomicalConfig.HO_CortProbLabels = [ ...
    "Frontal Pole"; ...
    "Insular Cortex"; ...
    "Superior Frontal Gyrus"; ...
    "Middle Frontal Gyrus"; ...
    "Inferior Frontal Gyrus, pars triangularis"; ...
    "Inferior Frontal Gyrus, pars opercularis"; ...
    "Precentral Gyrus"; ...
    "Temporal Pole"; ...
    "Superior Temporal Gyrus, anterior division"; ...
    "Superior Temporal Gyrus, posterior division"; ...
    "Middle Temporal Gyrus, anterior division"; ...
    "Middle Temporal Gyrus, posterior division"; ...
    "Middle Temporal Gyrus, temporooccipital part"; ...
    "Inferior Temporal Gyrus, anterior division"; ...
    "Inferior Temporal Gyrus, posterior division"; ...
    "Inferior Temporal Gyrus, temporooccipital part"; ...
    "Postcentral Gyrus"; ...
    "Superior Parietal Lobule"; ...
    "Supramarginal Gyrus, anterior division"; ...
    "Supramarginal Gyrus, posterior division"; ...
    "Angular Gyrus"; ...
    "Lateral Occipital Cortex, superior division"; ...
    "Lateral Occipital Cortex, inferior division"; ...
    "Intracalcarine Cortex"; ...
    "Frontal Medial Cortex"; ...
    "Juxtapositional Lobule Cortex"; ...
    "Subcallosal Cortex"; ...
    "Paracingulate Gyrus"; ...
    "Cingulate Gyrus, anterior division"; ...
    "Cingulate Gyrus, posterior division"; ...
    "Precuneous Cortex"; ...
    "Cuneal Cortex"; ...
    "Frontal Orbital Cortex"; ...
    "Parahippocampal Gyrus, anterior division"; ...
    "Parahippocampal Gyrus, posterior division"; ...
    "Lingual Gyrus"; ...
    "Temporal Fusiform Cortex, anterior division"; ...
    "Temporal Fusiform Cortex, posterior division"; ...
    "Temporal Occipital Fusiform Cortex"; ...
    "Occipital Fusiform Gyrus"; ...
    "Frontal Operculum Cortex"; ...
    "Central Opercular Cortex"; ...
    "Parietal Operculum Cortex"; ...
    "Planum Polare"; ...
    "Heschl's Gyrus"; ...
    "Planum Temporale"; ...
    "Supracalcarine Cortex"; ...
    "Occipital Pole" ...
];

% Harvard-Oxford subcortical probabilistic atlas usually has 21 volumes.
% Labels follow the FSL HarvardOxford-Subcortical.xml order.
% FSL XML is zero-indexed; MATLAB volumes are one-indexed.
% Therefore XML index 7 Brain-Stem corresponds to HO_sub_prob(:,:,:,8).
AnatomicalConfig.HO_SubProbLabels = [ ...
    "Left Cerebral White Matter"; ...
    "Left Cerebral Cortex"; ...
    "Left Lateral Ventricle"; ...
    "Left Thalamus"; ...
    "Left Caudate"; ...
    "Left Putamen"; ...
    "Left Pallidum"; ...
    "Brain-Stem"; ...
    "Left Hippocampus"; ...
    "Left Amygdala"; ...
    "Left Accumbens"; ...
    "Right Cerebral White Matter"; ...
    "Right Cerebral Cortex"; ...
    "Right Lateral Ventricle"; ...
    "Right Thalamus"; ...
    "Right Caudate"; ...
    "Right Putamen"; ...
    "Right Pallidum"; ...
    "Right Hippocampus"; ...
    "Right Amygdala"; ...
    "Right Accumbens" ...
];

% A manual affine is dataset-specific.  GSP supplies its independently
% verified affine through the catalog; HCP and BSNIP2 use their NIfTI
% component header rather than inheriting the GSP coordinate system.
AnatomicalConfig.manual_mni_affine = manualMNIAffine;
AnatomicalConfig = merge_COMPASS_config(AnatomicalConfig, configOverride);

% ------------------------------------------------------------
% Load atlases
% ------------------------------------------------------------

HO_cort_prob = load_prob_atlas_optional( ...
    AnatomicalConfig.HO_cort_prob_file, ref_size, 'Harvard-Oxford cortical prob');

HO_sub_prob = load_prob_atlas_optional( ...
    AnatomicalConfig.HO_sub_prob_file, ref_size, 'Harvard-Oxford subcortical prob');

Cerebellum_prob_4d = load_prob_atlas_optional( ...
    AnatomicalConfig.Cerebellum_prob_file, ref_size, 'FSL Cerebellum MNIfnirt prob');

Yeo7_file = first_existing_file(AnatomicalConfig.Yeo7_file_candidates);

Yeo7 = load_label_atlas_optional(Yeo7_file, ref_size, 'Yeo 7-network label');

if isempty(Yeo7)
    fprintf('Yeo 7-network atlas unavailable. Yeo7 diagnostics will be NaN/unavailable.\n');
else
    fprintf('Loaded Yeo 7-network atlas: %s\n', Yeo7_file);
end

% ------------------------------------------------------------
% Build broad probability maps
% ------------------------------------------------------------

if ~isempty(HO_cort_prob)
    CortexProb = min(sum(HO_cort_prob, 4), single(1));
else
    CortexProb = [];
end

% Dataset-level mask/atlas overlap is a geometry diagnostic independent of
% component classification. Large between-dataset differences can reveal
% cropping, orientation, or atlas-grid problems.
GeometryDiagnostics = struct();
GeometryDiagnostics.FunctionalVoxelCount = nnz(func_mask);
GeometryDiagnostics.CortexMaskCoverage = mask_coverage(func_mask, CortexProb);
GeometryDiagnostics.CortexInsideFunctionalMask = atlas_inside_mask(func_mask, CortexProb);
GeometryDiagnostics.Yeo7MaskCoverage = mask_coverage(func_mask, Yeo7);
GeometryDiagnostics.Yeo7InsideFunctionalMask = atlas_inside_mask(func_mask, Yeo7);

fprintf('\nAtlas / functional-mask coverage diagnostics\n');
fprintf('  Functional voxels:                 %d\n', GeometryDiagnostics.FunctionalVoxelCount);
fprintf('  Functional mask covered by cortex: %.4f\n', GeometryDiagnostics.CortexMaskCoverage);
fprintf('  Cortical atlas inside func mask:    %.4f\n', GeometryDiagnostics.CortexInsideFunctionalMask);
fprintf('  Functional mask covered by Yeo7:   %.4f\n', GeometryDiagnostics.Yeo7MaskCoverage);
fprintf('  Yeo7 atlas inside func mask:        %.4f\n', GeometryDiagnostics.Yeo7InsideFunctionalMask);

if ~isempty(HO_sub_prob)

    nSub = size(HO_sub_prob, 4);

    if numel(AnatomicalConfig.HO_SubProbLabels) == nSub
        sub_labels = AnatomicalConfig.HO_SubProbLabels;
    else
        warning('Unexpected number of Harvard-Oxford subcortical volumes. Using generic sub labels.');
        sub_labels = "SubVol_" + string((1:nSub)');
    end

    sub_labels_lower = lower(strtrim(sub_labels));

    subgray_idx = ...
        contains(sub_labels_lower, "thalamus") | ...
        contains(sub_labels_lower, "caudate") | ...
        contains(sub_labels_lower, "putamen") | ...
        contains(sub_labels_lower, "pallidum") | ...
        contains(sub_labels_lower, "hippocampus") | ...
        contains(sub_labels_lower, "amygdala") | ...
        contains(sub_labels_lower, "accumbens");

    brainstem_idx = ...
        contains(sub_labels_lower, "brain-stem") | ...
        contains(sub_labels_lower, "brainstem");

    ventricle_idx = contains(sub_labels_lower, "ventricle");
    wm_idx = contains(sub_labels_lower, "white matter");

    SubcorticalGrayProb = make_broad_prob(HO_sub_prob, subgray_idx, ref_size);
    BrainstemProb       = make_broad_prob(HO_sub_prob, brainstem_idx, ref_size);
    VentricleProb       = make_broad_prob(HO_sub_prob, ventricle_idx, ref_size);
    WhiteMatterProb     = make_broad_prob(HO_sub_prob, wm_idx, ref_size);

else

    sub_labels = strings(0,1);
    SubcorticalGrayProb = [];
    BrainstemProb = [];
    VentricleProb = [];
    WhiteMatterProb = [];

end

% Broad cerebellum probability comes from the separate FSL Cerebellum atlas.
% It is NOT derived from Harvard-Oxford.
if ~isempty(Cerebellum_prob_4d)
    CerebellumProb = min(sum(Cerebellum_prob_4d, 4), single(1));
else
    CerebellumProb = [];
end

% ------------------------------------------------------------
% Build Allen-style / NeuroMark-style 7-domain probability maps
% ------------------------------------------------------------
% These are broad heuristic domain maps constructed from available
% anatomical and Yeo resources:
%   SC  = core subcortical gray probability
%   AUD = auditory temporal cortex probability
%   SM  = Yeo somatomotor plus sensorimotor HO regions
%   VIS = Yeo visual plus occipital/visual HO regions
%   CC  = Yeo dorsal attention, salience, and frontoparietal/control plus
%         frontal/parietal/cingulo-opercular HO regions
%   DM  = Yeo default mode plus medial/parietal/temporal DM-like HO regions
%   CB  = FSL cerebellum probability
%
% The maps may overlap. Domain assignment is diagnostic and is based on
% maximum energy/support overlap, not on mutually exclusive parcellation.

AllenDomainProb = build_allen_domain_probability_maps( ...
    ref_size, ...
    HO_cort_prob, ...
    AnatomicalConfig.HO_CortProbLabels, ...
    HO_sub_prob, ...
    sub_labels, ...
    Yeo7, ...
    AnatomicalConfig.Yeo7Labels, ...
    SubcorticalGrayProb, ...
    BrainstemProb, ...
    CerebellumProb, ...
    AnatomicalConfig);

% Free memory after reducing 4D atlases to broad probability maps.
% After this point the script only needs the broad maps:
%   CortexProb, SubcorticalGrayProb, BrainstemProb, VentricleProb,
%   WhiteMatterProb, CerebellumProb, AllenDomainProb.
clear HO_cort_prob HO_sub_prob Cerebellum_prob_4d

% ------------------------------------------------------------
% Build coordinate maps and coordinate-derived masks
% ------------------------------------------------------------

[Coord, CoordinateInfo] = make_coordinate_maps( ...
    ref_size, headerInfo, AnatomicalConfig);

if CoordinateInfo.Available
    X = Coord.X;
    Y = Coord.Y;
    Z = Coord.Z;

    PosteriorFossaMask = ...
        Y <= AnatomicalConfig.posterior_fossa_y_thresh & ...
        Z <= AnatomicalConfig.posterior_fossa_z_thresh & ...
        func_mask;

    InferiorMask = ...
        Z <= AnatomicalConfig.inferior_z_thresh & ...
        func_mask;

    DeepInferiorMask = ...
        Z <= AnatomicalConfig.deep_inferior_z_thresh & ...
        func_mask;

    BrainstemLikeCoordMask = ...
        abs(X) <= AnatomicalConfig.brainstem_abs_x_max & ...
        Y >= AnatomicalConfig.brainstem_y_range(1) & ...
        Y <= AnatomicalConfig.brainstem_y_range(2) & ...
        Z >= AnatomicalConfig.brainstem_z_range(1) & ...
        Z <= AnatomicalConfig.brainstem_z_range(2) & ...
        func_mask;

    MidlineMask = abs(X) <= AnatomicalConfig.midline_abs_x_thresh & func_mask;
    LeftMask = X <= AnatomicalConfig.left_x_thresh & func_mask;
    RightMask = X >= AnatomicalConfig.right_x_thresh & func_mask;

else

    warning('MNI coordinate maps unavailable. Coordinate-derived anatomical flags will be NaN/unavailable.');

    PosteriorFossaMask = [];
    InferiorMask = [];
    DeepInferiorMask = [];
    BrainstemLikeCoordMask = [];
    MidlineMask = [];
    LeftMask = [];
    RightMask = [];

end

% ------------------------------------------------------------
% Allocate output arrays
% ------------------------------------------------------------

IC = (1:nIC)';

ActiveVoxelCount = zeros(nIC,1);
TotalActivationSupport = NaN(nIC,1);

CentroidX = NaN(nIC,1);
CentroidY = NaN(nIC,1);
CentroidZ = NaN(nIC,1);

PeakX = NaN(nIC,1);
PeakY = NaN(nIC,1);
PeakZ = NaN(nIC,1);
PeakAbsZ = NaN(nIC,1);

CortexActivationFrac = NaN(nIC,1);
CortexEnergyFrac = NaN(nIC,1);

SubcorticalGrayActivationFrac = NaN(nIC,1);
SubcorticalGrayEnergyFrac = NaN(nIC,1);

BrainstemActivationFrac = NaN(nIC,1);
BrainstemEnergyFrac = NaN(nIC,1);

VentricleActivationFrac = NaN(nIC,1);
VentricleEnergyFrac = NaN(nIC,1);

WhiteMatterActivationFrac = NaN(nIC,1);
WhiteMatterEnergyFrac = NaN(nIC,1);

CerebellumActivationFrac = NaN(nIC,1);
CerebellumEnergyFrac = NaN(nIC,1);

PosteriorFossaActivationFrac = NaN(nIC,1);
PosteriorFossaEnergyFrac = NaN(nIC,1);

InferiorActivationFrac = NaN(nIC,1);
InferiorEnergyFrac = NaN(nIC,1);

DeepInferiorActivationFrac = NaN(nIC,1);
DeepInferiorEnergyFrac = NaN(nIC,1);

BrainstemCoordActivationFrac = NaN(nIC,1);
BrainstemCoordEnergyFrac = NaN(nIC,1);

MidlineActivationFrac = NaN(nIC,1);
LeftActivationFrac = NaN(nIC,1);
RightActivationFrac = NaN(nIC,1);
LateralityIndexActivation = NaN(nIC,1);

MidlineEnergyFrac = NaN(nIC,1);
LeftEnergyFrac = NaN(nIC,1);
RightEnergyFrac = NaN(nIC,1);
LateralityIndexEnergy = NaN(nIC,1);

DominantAnatomicalRegion = strings(nIC,1);
DominantAnatomicalEnergyFrac = NaN(nIC,1);
AnatomicalProfile = strings(nIC,1);

TinyPosteriorFossaFlag = false(nIC,1);
TinyBrainstemLikeFlag = false(nIC,1);
TinyCerebellumLikeFlag = false(nIC,1);
VentricleAdjacentFlag = false(nIC,1);
InferiorFocalFlag = false(nIC,1);
BrainstemReviewFlag = false(nIC,1);
CerebellumReviewFlag = false(nIC,1);
StrongLateralityFlag = false(nIC,1);
AnatomicalReviewFlag = false(nIC,1);

% ------------------------------------------------------------
% Yeo 7 diagnostics: both energy-based and activation/support-based labels
% ------------------------------------------------------------

nYeo7 = 7;

% Per-domain fractions.
% "Total" means fraction of the whole active component support/energy.
% "WithinYeo" means fraction after restricting only to active voxels that
% fall somewhere inside the Yeo atlas.
Yeo7ActivationFracTotal = NaN(nIC,nYeo7);
Yeo7EnergyFracTotal = NaN(nIC,nYeo7);
Yeo7ActivationFracWithinYeo = NaN(nIC,nYeo7);
Yeo7EnergyFracWithinYeo = NaN(nIC,nYeo7);

% Overall coverage by any Yeo parcel.
Yeo7CoverageActivationFrac = NaN(nIC,1);
Yeo7CoverageEnergyFrac = NaN(nIC,1);

% Energy-based dominant Yeo assignment.
DominantYeo7Network_Energy = strings(nIC,1);
DominantYeo7Network_Energy(:) = "unavailable";

DominantYeo7EnergyFracTotal_EnergyLabel = NaN(nIC,1);
DominantYeo7EnergyFracWithinYeo_EnergyLabel = NaN(nIC,1);
DominantYeo7ActivationFracTotal_EnergyLabel = NaN(nIC,1);
DominantYeo7ActivationFracWithinYeo_EnergyLabel = NaN(nIC,1);

% Activation/support-based dominant Yeo assignment.
DominantYeo7Network_Activation = strings(nIC,1);
DominantYeo7Network_Activation(:) = "unavailable";

DominantYeo7ActivationFracTotal_ActivationLabel = NaN(nIC,1);
DominantYeo7ActivationFracWithinYeo_ActivationLabel = NaN(nIC,1);
DominantYeo7EnergyFracTotal_ActivationLabel = NaN(nIC,1);
DominantYeo7EnergyFracWithinYeo_ActivationLabel = NaN(nIC,1);

% ------------------------------------------------------------
% Allen-style / NeuroMark-style 7-domain diagnostics
% ------------------------------------------------------------

nAllenDomains = numel(AnatomicalConfig.AllenDomainLabels);

AllenDomainActivationFracTotal = NaN(nIC,nAllenDomains);
AllenDomainEnergyFracTotal = NaN(nIC,nAllenDomains);
AllenDomainActivationFracWithinDomain = NaN(nIC,nAllenDomains);
AllenDomainEnergyFracWithinDomain = NaN(nIC,nAllenDomains);

AllenDomainCoverageActivationFrac = NaN(nIC,1);
AllenDomainCoverageEnergyFrac = NaN(nIC,1);

DominantAllenDomain_Energy = strings(nIC,1);
DominantAllenDomain_Energy(:) = "unavailable";

DominantAllenDomainEnergyFracTotal_EnergyLabel = NaN(nIC,1);
DominantAllenDomainEnergyFracWithinDomain_EnergyLabel = NaN(nIC,1);
DominantAllenDomainActivationFracTotal_EnergyLabel = NaN(nIC,1);
DominantAllenDomainActivationFracWithinDomain_EnergyLabel = NaN(nIC,1);

DominantAllenDomain_Activation = strings(nIC,1);
DominantAllenDomain_Activation(:) = "unavailable";

DominantAllenDomainActivationFracTotal_ActivationLabel = NaN(nIC,1);
DominantAllenDomainActivationFracWithinDomain_ActivationLabel = NaN(nIC,1);
DominantAllenDomainEnergyFracTotal_ActivationLabel = NaN(nIC,1);
DominantAllenDomainEnergyFracWithinDomain_ActivationLabel = NaN(nIC,1);

% ------------------------------------------------------------
% Main loop
% ------------------------------------------------------------

fprintf('\nComputing anatomical features for %d components...\n', nIC);

n_func_vox = nnz(func_mask);

for ic = 1:nIC

    vol = double(ic_data(:,:,:,ic));

    vals = vol(func_mask);
    vals = vals(isfinite(vals));

    if numel(vals) < 10 || std(vals) <= eps
        AnatomicalProfile(ic) = "degenerate/empty spatial map";
        DominantAnatomicalRegion(ic) = "unavailable";
        continue;
    end

    mu = mean(vals);
    sig = std(vals);

    zvol = NaN(ref_size);
    temp_vals = vol(func_mask);
    zvol(func_mask) = (temp_vals - mu) ./ sig;

    if AnatomicalConfig.use_abs_activation
        active = abs(zvol) >= AnatomicalConfig.z_thresh & func_mask & isfinite(zvol);
    else
        active = zvol >= AnatomicalConfig.z_thresh & func_mask & isfinite(zvol);
    end

    n_active = nnz(active);
    ActiveVoxelCount(ic) = n_active;
    TotalActivationSupport(ic) = n_active / max(n_func_vox,1);

    if n_active == 0
        AnatomicalProfile(ic) = "no suprathreshold activation";
        DominantAnatomicalRegion(ic) = "unavailable";
        continue;
    end

    switch lower(AnatomicalConfig.energy_transform)
        case 'abs'
            energy_vol = abs(zvol);
        case 'logabs'
            energy_vol = log1p(abs(zvol));
        otherwise
            error('Unknown AnatomicalConfig.energy_transform.');
    end

    % --------------------------------------------------------
    % Centroid and peak coordinates
    % --------------------------------------------------------

    if CoordinateInfo.Available

        w = energy_vol(active);
        wsum = sum(w) + eps;

        CentroidX(ic) = sum(X(active) .* w) / wsum;
        CentroidY(ic) = sum(Y(active) .* w) / wsum;
        CentroidZ(ic) = sum(Z(active) .* w) / wsum;

        active_idx = find(active);
        [PeakAbsZ(ic), local_peak_idx] = max(abs(zvol(active)));
        peak_idx = active_idx(local_peak_idx);

        PeakX(ic) = X(peak_idx);
        PeakY(ic) = Y(peak_idx);
        PeakZ(ic) = Z(peak_idx);

    end

    % --------------------------------------------------------
    % Soft atlas fractions
    % --------------------------------------------------------

    [CortexActivationFrac(ic), CortexEnergyFrac(ic)] = ...
        soft_prob_fractions(CortexProb, active, energy_vol);

    [SubcorticalGrayActivationFrac(ic), SubcorticalGrayEnergyFrac(ic)] = ...
        soft_prob_fractions(SubcorticalGrayProb, active, energy_vol);

    [BrainstemActivationFrac(ic), BrainstemEnergyFrac(ic)] = ...
        soft_prob_fractions(BrainstemProb, active, energy_vol);

    [VentricleActivationFrac(ic), VentricleEnergyFrac(ic)] = ...
        soft_prob_fractions(VentricleProb, active, energy_vol);

    [WhiteMatterActivationFrac(ic), WhiteMatterEnergyFrac(ic)] = ...
        soft_prob_fractions(WhiteMatterProb, active, energy_vol);

    [CerebellumActivationFrac(ic), CerebellumEnergyFrac(ic)] = ...
        soft_prob_fractions(CerebellumProb, active, energy_vol);

    % --------------------------------------------------------
    % Coordinate-derived fractions
    % --------------------------------------------------------

    [PosteriorFossaActivationFrac(ic), PosteriorFossaEnergyFrac(ic)] = ...
        binary_mask_fractions(PosteriorFossaMask, active, energy_vol);

    [InferiorActivationFrac(ic), InferiorEnergyFrac(ic)] = ...
        binary_mask_fractions(InferiorMask, active, energy_vol);

    [DeepInferiorActivationFrac(ic), DeepInferiorEnergyFrac(ic)] = ...
        binary_mask_fractions(DeepInferiorMask, active, energy_vol);

    [BrainstemCoordActivationFrac(ic), BrainstemCoordEnergyFrac(ic)] = ...
        binary_mask_fractions(BrainstemLikeCoordMask, active, energy_vol);

    [MidlineActivationFrac(ic), MidlineEnergyFrac(ic)] = ...
        binary_mask_fractions(MidlineMask, active, energy_vol);

    [LeftActivationFrac(ic), LeftEnergyFrac(ic)] = ...
        binary_mask_fractions(LeftMask, active, energy_vol);

    [RightActivationFrac(ic), RightEnergyFrac(ic)] = ...
        binary_mask_fractions(RightMask, active, energy_vol);

    LateralityIndexActivation(ic) = ...
        (RightActivationFrac(ic) - LeftActivationFrac(ic)) / ...
        (RightActivationFrac(ic) + LeftActivationFrac(ic) + eps);

    LateralityIndexEnergy(ic) = ...
        (RightEnergyFrac(ic) - LeftEnergyFrac(ic)) / ...
        (RightEnergyFrac(ic) + LeftEnergyFrac(ic) + eps);

    % --------------------------------------------------------
    % Dominant broad anatomical region
    % --------------------------------------------------------

    broad_names = [ ...
        "Cortex"; ...
        "SubcorticalGray"; ...
        "Brainstem"; ...
        "Cerebellum"; ...
        "Ventricle"; ...
        "WhiteMatter" ...
    ];

    broad_energy = [ ...
        CortexEnergyFrac(ic); ...
        SubcorticalGrayEnergyFrac(ic); ...
        BrainstemEnergyFrac(ic); ...
        CerebellumEnergyFrac(ic); ...
        VentricleEnergyFrac(ic); ...
        WhiteMatterEnergyFrac(ic) ...
    ];

    valid_broad = isfinite(broad_energy);

    if any(valid_broad)
        broad_energy_temp = broad_energy;
        broad_energy_temp(~valid_broad) = -Inf;
        [DominantAnatomicalEnergyFrac(ic), dom_idx] = max(broad_energy_temp);

        if DominantAnatomicalEnergyFrac(ic) > 0
            DominantAnatomicalRegion(ic) = broad_names(dom_idx);
        else
            DominantAnatomicalRegion(ic) = "unlabeled/uncertain";
        end
    else
        DominantAnatomicalRegion(ic) = "unavailable";
    end

    % --------------------------------------------------------
    % Yeo 7 functional-domain diagnostic overlap
    % --------------------------------------------------------
    
    if ~isempty(Yeo7)
    
        [act_total, en_total, act_within, en_within, cov_act, cov_en, ...
            dom_label_energy, dom_idx_energy, ...
            dom_label_activation, dom_idx_activation] = compute_label_domain_overlap_dual( ...
                Yeo7, AnatomicalConfig.Yeo7Labels, active, energy_vol, ...
                AnatomicalConfig.min_yeo_coverage_activation, ...
                AnatomicalConfig.min_yeo_coverage_energy);
    
        Yeo7ActivationFracTotal(ic,:) = act_total;
        Yeo7EnergyFracTotal(ic,:) = en_total;
        Yeo7ActivationFracWithinYeo(ic,:) = act_within;
        Yeo7EnergyFracWithinYeo(ic,:) = en_within;
        Yeo7CoverageActivationFrac(ic) = cov_act;
        Yeo7CoverageEnergyFrac(ic) = cov_en;
    
        % Energy-based dominant Yeo assignment
        DominantYeo7Network_Energy(ic) = dom_label_energy;
    
        if isfinite(dom_idx_energy) && dom_idx_energy >= 1
            DominantYeo7EnergyFracTotal_EnergyLabel(ic) = en_total(dom_idx_energy);
            DominantYeo7EnergyFracWithinYeo_EnergyLabel(ic) = en_within(dom_idx_energy);
            DominantYeo7ActivationFracTotal_EnergyLabel(ic) = act_total(dom_idx_energy);
            DominantYeo7ActivationFracWithinYeo_EnergyLabel(ic) = act_within(dom_idx_energy);
        end
    
        % Activation/support-based dominant Yeo assignment
        DominantYeo7Network_Activation(ic) = dom_label_activation;
    
        if isfinite(dom_idx_activation) && dom_idx_activation >= 1
            DominantYeo7ActivationFracTotal_ActivationLabel(ic) = act_total(dom_idx_activation);
            DominantYeo7ActivationFracWithinYeo_ActivationLabel(ic) = act_within(dom_idx_activation);
            DominantYeo7EnergyFracTotal_ActivationLabel(ic) = en_total(dom_idx_activation);
            DominantYeo7EnergyFracWithinYeo_ActivationLabel(ic) = en_within(dom_idx_activation);
        end
    
    end

    % --------------------------------------------------------
    % Allen-style / NeuroMark-style 7-domain diagnostic overlap
    % --------------------------------------------------------

    if ~isempty(AllenDomainProb)

        [allen_act_total, allen_en_total, allen_act_within, allen_en_within, ...
            allen_cov_act, allen_cov_en, ...
            allen_label_energy, allen_idx_energy, ...
            allen_label_activation, allen_idx_activation] = compute_prob_domain_overlap_dual( ...
                AllenDomainProb, AnatomicalConfig.AllenDomainLabels, active, energy_vol, ...
                AnatomicalConfig.min_allen_domain_coverage_activation, ...
                AnatomicalConfig.min_allen_domain_coverage_energy);

        AllenDomainActivationFracTotal(ic,:) = allen_act_total;
        AllenDomainEnergyFracTotal(ic,:) = allen_en_total;
        AllenDomainActivationFracWithinDomain(ic,:) = allen_act_within;
        AllenDomainEnergyFracWithinDomain(ic,:) = allen_en_within;

        AllenDomainCoverageActivationFrac(ic) = allen_cov_act;
        AllenDomainCoverageEnergyFrac(ic) = allen_cov_en;

        DominantAllenDomain_Energy(ic) = allen_label_energy;

        if isfinite(allen_idx_energy) && allen_idx_energy >= 1
            DominantAllenDomainEnergyFracTotal_EnergyLabel(ic) = allen_en_total(allen_idx_energy);
            DominantAllenDomainEnergyFracWithinDomain_EnergyLabel(ic) = allen_en_within(allen_idx_energy);
            DominantAllenDomainActivationFracTotal_EnergyLabel(ic) = allen_act_total(allen_idx_energy);
            DominantAllenDomainActivationFracWithinDomain_EnergyLabel(ic) = allen_act_within(allen_idx_energy);
        end

        DominantAllenDomain_Activation(ic) = allen_label_activation;

        if isfinite(allen_idx_activation) && allen_idx_activation >= 1
            DominantAllenDomainActivationFracTotal_ActivationLabel(ic) = allen_act_total(allen_idx_activation);
            DominantAllenDomainActivationFracWithinDomain_ActivationLabel(ic) = allen_act_within(allen_idx_activation);
            DominantAllenDomainEnergyFracTotal_ActivationLabel(ic) = allen_en_total(allen_idx_activation);
            DominantAllenDomainEnergyFracWithinDomain_ActivationLabel(ic) = allen_en_within(allen_idx_activation);
        end

    end

    % --------------------------------------------------------
    % Review flags
    % --------------------------------------------------------

    TinyPosteriorFossaFlag(ic) = ...
        TotalActivationSupport(ic) < AnatomicalConfig.tiny_support_thresh && ...
        PosteriorFossaActivationFrac(ic) >= AnatomicalConfig.posterior_fossa_review_frac;

    TinyBrainstemLikeFlag(ic) = ...
        TotalActivationSupport(ic) < AnatomicalConfig.tiny_support_thresh && ...
        ( ...
            BrainstemActivationFrac(ic) >= AnatomicalConfig.brainstem_prob_review_frac || ...
            BrainstemCoordActivationFrac(ic) >= AnatomicalConfig.brainstem_coord_review_frac ...
        );

    TinyCerebellumLikeFlag(ic) = ...
        TotalActivationSupport(ic) < AnatomicalConfig.tiny_support_thresh && ...
        CerebellumActivationFrac(ic) >= AnatomicalConfig.cerebellum_prob_review_frac;

    VentricleAdjacentFlag(ic) = ...
        VentricleActivationFrac(ic) >= AnatomicalConfig.ventricle_review_frac || ...
        VentricleEnergyFrac(ic) >= AnatomicalConfig.ventricle_review_frac;

    InferiorFocalFlag(ic) = ...
        TotalActivationSupport(ic) < AnatomicalConfig.focal_support_thresh && ...
        InferiorActivationFrac(ic) >= AnatomicalConfig.inferior_focal_frac;

    BrainstemReviewFlag(ic) = ...
        BrainstemEnergyFrac(ic) >= AnatomicalConfig.brainstem_prob_review_frac || ...
        BrainstemCoordEnergyFrac(ic) >= AnatomicalConfig.brainstem_coord_review_frac;

    CerebellumReviewFlag(ic) = ...
        CerebellumEnergyFrac(ic) >= AnatomicalConfig.cerebellum_prob_review_frac;

    StrongLateralityFlag(ic) = ...
        abs(LateralityIndexEnergy(ic)) >= AnatomicalConfig.strong_laterality_abs_thresh;

    AnatomicalReviewFlag(ic) = ...
        TinyPosteriorFossaFlag(ic) || ...
        TinyBrainstemLikeFlag(ic) || ...
        TinyCerebellumLikeFlag(ic) || ...
        VentricleAdjacentFlag(ic) || ...
        InferiorFocalFlag(ic);

    % --------------------------------------------------------
    % Human-readable profile
    % --------------------------------------------------------

    if TinyBrainstemLikeFlag(ic)
        AnatomicalProfile(ic) = "tiny brainstem-like focal review";
    elseif TinyCerebellumLikeFlag(ic)
        AnatomicalProfile(ic) = "tiny cerebellum-like focal review";
    elseif TinyPosteriorFossaFlag(ic)
        AnatomicalProfile(ic) = "tiny posterior-fossa focal review";
    elseif VentricleAdjacentFlag(ic)
        AnatomicalProfile(ic) = "ventricle-adjacent review";
    elseif InferiorFocalFlag(ic)
        AnatomicalProfile(ic) = "inferior focal review";
    elseif BrainstemReviewFlag(ic) && CerebellumReviewFlag(ic)
        AnatomicalProfile(ic) = "brainstem-cerebellum/posterior-fossa involvement";
    elseif BrainstemReviewFlag(ic)
        AnatomicalProfile(ic) = "brainstem/posterior-fossa involvement";
    elseif CerebellumReviewFlag(ic)
        AnatomicalProfile(ic) = "cerebellum/posterior-fossa involvement";
    elseif CortexEnergyFrac(ic) >= AnatomicalConfig.cortex_dominant_energy_frac || ...
            CortexActivationFrac(ic) >= AnatomicalConfig.cortex_dominant_activation_frac
        AnatomicalProfile(ic) = "cortical-dominant";
    elseif CortexEnergyFrac(ic) >= AnatomicalConfig.cortical_mixed_energy_frac && ...
            SubcorticalGrayEnergyFrac(ic) >= AnatomicalConfig.subcortical_mixed_energy_frac
        AnatomicalProfile(ic) = "cortical-subcortical mixed";
    elseif SubcorticalGrayEnergyFrac(ic) >= AnatomicalConfig.subcortical_dominant_energy_frac
        AnatomicalProfile(ic) = "subcortical-gray dominant";
    elseif WhiteMatterEnergyFrac(ic) >= AnatomicalConfig.white_matter_overlap_energy_frac
        AnatomicalProfile(ic) = "white-matter anatomical overlap";
    elseif PosteriorFossaEnergyFrac(ic) >= AnatomicalConfig.posterior_fossa_profile_energy_frac
        AnatomicalProfile(ic) = "posterior-fossa coordinate profile";
    elseif InferiorEnergyFrac(ic) >= AnatomicalConfig.inferior_profile_energy_frac
        AnatomicalProfile(ic) = "inferior coordinate profile";
    else
        AnatomicalProfile(ic) = "mixed/uncertain anatomy";
    end

    if mod(ic,10) == 0
        fprintf('  %d / %d done\n', ic, nIC);
    end

end

% ------------------------------------------------------------
% Build tables
% ------------------------------------------------------------

T_anatomy = table( ...
    IC, ...
    AnatomicalProfile, ...
    DominantAnatomicalRegion, ...
    DominantAnatomicalEnergyFrac, ...
    TotalActivationSupport, ...
    ActiveVoxelCount, ...
    CentroidX, CentroidY, CentroidZ, ...
    PeakX, PeakY, PeakZ, PeakAbsZ, ...
    CortexActivationFrac, CortexEnergyFrac, ...
    SubcorticalGrayActivationFrac, SubcorticalGrayEnergyFrac, ...
    BrainstemActivationFrac, BrainstemEnergyFrac, ...
    CerebellumActivationFrac, CerebellumEnergyFrac, ...
    VentricleActivationFrac, VentricleEnergyFrac, ...
    WhiteMatterActivationFrac, WhiteMatterEnergyFrac, ...
    PosteriorFossaActivationFrac, PosteriorFossaEnergyFrac, ...
    InferiorActivationFrac, InferiorEnergyFrac, ...
    DeepInferiorActivationFrac, DeepInferiorEnergyFrac, ...
    BrainstemCoordActivationFrac, BrainstemCoordEnergyFrac, ...
    MidlineActivationFrac, LeftActivationFrac, RightActivationFrac, LateralityIndexActivation, ...
    MidlineEnergyFrac, LeftEnergyFrac, RightEnergyFrac, LateralityIndexEnergy, ...
    StrongLateralityFlag, ...
    TinyPosteriorFossaFlag, ...
    TinyBrainstemLikeFlag, ...
    TinyCerebellumLikeFlag, ...
    VentricleAdjacentFlag, ...
    InferiorFocalFlag, ...
    BrainstemReviewFlag, ...
    CerebellumReviewFlag, ...
    AnatomicalReviewFlag, ...
    DominantYeo7Network_Energy, ...
    DominantYeo7EnergyFracTotal_EnergyLabel, ...
    DominantYeo7EnergyFracWithinYeo_EnergyLabel, ...
    DominantYeo7ActivationFracTotal_EnergyLabel, ...
    DominantYeo7ActivationFracWithinYeo_EnergyLabel, ...
    DominantYeo7Network_Activation, ...
    DominantYeo7ActivationFracTotal_ActivationLabel, ...
    DominantYeo7ActivationFracWithinYeo_ActivationLabel, ...
    DominantYeo7EnergyFracTotal_ActivationLabel, ...
    DominantYeo7EnergyFracWithinYeo_ActivationLabel, ...
    Yeo7CoverageActivationFrac, ...
    Yeo7CoverageEnergyFrac, ...
    DominantAllenDomain_Energy, ...
    DominantAllenDomainEnergyFracTotal_EnergyLabel, ...
    DominantAllenDomainEnergyFracWithinDomain_EnergyLabel, ...
    DominantAllenDomainActivationFracTotal_EnergyLabel, ...
    DominantAllenDomainActivationFracWithinDomain_EnergyLabel, ...
    DominantAllenDomain_Activation, ...
    DominantAllenDomainActivationFracTotal_ActivationLabel, ...
    DominantAllenDomainActivationFracWithinDomain_ActivationLabel, ...
    DominantAllenDomainEnergyFracTotal_ActivationLabel, ...
    DominantAllenDomainEnergyFracWithinDomain_ActivationLabel, ...
    AllenDomainCoverageActivationFrac, ...
    AllenDomainCoverageEnergyFrac ...
);

T_anatomy_review = sortrows(T_anatomy, ...
    {'AnatomicalReviewFlag','TinyBrainstemLikeFlag','TinyCerebellumLikeFlag','TinyPosteriorFossaFlag','VentricleAdjacentFlag','InferiorFocalFlag'}, ...
    {'descend','descend','descend','descend','descend','descend'});

Yeo7Names = matlab.lang.makeValidName(AnatomicalConfig.Yeo7Labels);

T_yeo7_activation_total = array2table(Yeo7ActivationFracTotal, ...
    'VariableNames', cellstr("ActTotal_" + Yeo7Names'));
T_yeo7_activation_total.IC = IC;
T_yeo7_activation_total = movevars(T_yeo7_activation_total, 'IC', 'Before', 1);

T_yeo7_energy_total = array2table(Yeo7EnergyFracTotal, ...
    'VariableNames', cellstr("EnergyTotal_" + Yeo7Names'));
T_yeo7_energy_total.IC = IC;
T_yeo7_energy_total = movevars(T_yeo7_energy_total, 'IC', 'Before', 1);

T_yeo7_activation_within = array2table(Yeo7ActivationFracWithinYeo, ...
    'VariableNames', cellstr("ActWithinYeo_" + Yeo7Names'));
T_yeo7_activation_within.IC = IC;
T_yeo7_activation_within = movevars(T_yeo7_activation_within, 'IC', 'Before', 1);

T_yeo7_energy_within = array2table(Yeo7EnergyFracWithinYeo, ...
    'VariableNames', cellstr("EnergyWithinYeo_" + Yeo7Names'));
T_yeo7_energy_within.IC = IC;
T_yeo7_energy_within = movevars(T_yeo7_energy_within, 'IC', 'Before', 1);

AllenDomainNames = matlab.lang.makeValidName(AnatomicalConfig.AllenDomainLabels);

T_allen_domain_activation_total = array2table(AllenDomainActivationFracTotal, ...
    'VariableNames', cellstr("AllenActTotal_" + AllenDomainNames'));
T_allen_domain_activation_total.IC = IC;
T_allen_domain_activation_total = movevars(T_allen_domain_activation_total, 'IC', 'Before', 1);

T_allen_domain_energy_total = array2table(AllenDomainEnergyFracTotal, ...
    'VariableNames', cellstr("AllenEnergyTotal_" + AllenDomainNames'));
T_allen_domain_energy_total.IC = IC;
T_allen_domain_energy_total = movevars(T_allen_domain_energy_total, 'IC', 'Before', 1);

T_allen_domain_activation_within = array2table(AllenDomainActivationFracWithinDomain, ...
    'VariableNames', cellstr("AllenActWithinDomain_" + AllenDomainNames'));
T_allen_domain_activation_within.IC = IC;
T_allen_domain_activation_within = movevars(T_allen_domain_activation_within, 'IC', 'Before', 1);

T_allen_domain_energy_within = array2table(AllenDomainEnergyFracWithinDomain, ...
    'VariableNames', cellstr("AllenEnergyWithinDomain_" + AllenDomainNames'));
T_allen_domain_energy_within.IC = IC;
T_allen_domain_energy_within = movevars(T_allen_domain_energy_within, 'IC', 'Before', 1);

OverlapQuantileProbabilities = [0 0.10 0.25 0.50 0.75 0.90 1];
OverlapQuantileNames = {'Min','P10','P25','Median','P75','P90','Max'};
OverlapMetricNames = [ ...
    "CortexEnergyFrac"; ...
    "CortexActivationFrac"; ...
    "Yeo7CoverageEnergyFrac"; ...
    "Yeo7CoverageActivationFrac"];
OverlapQuantileValues = NaN(numel(OverlapMetricNames), ...
    numel(OverlapQuantileProbabilities));

for metric_idx = 1:numel(OverlapMetricNames)
    metric_values = T_anatomy.(OverlapMetricNames(metric_idx));
    metric_values = metric_values(isfinite(metric_values));
    if ~isempty(metric_values)
        OverlapQuantileValues(metric_idx,:) = quantile( ...
            metric_values, OverlapQuantileProbabilities);
    end
end

OverlapQuantileTable = array2table(OverlapQuantileValues, ...
    'VariableNames', OverlapQuantileNames);
OverlapQuantileTable.Metric = OverlapMetricNames;
OverlapQuantileTable = movevars(OverlapQuantileTable, 'Metric', 'Before', 1);

fprintf('\nAnatomical overlap quantiles\n');
disp(OverlapQuantileTable);

% ------------------------------------------------------------
% Store output struct
% ------------------------------------------------------------

AnatomicalEval = struct();

AnatomicalEval.Config = AnatomicalConfig;
AnatomicalEval.AtlasFiles.HO_cort_prob = AnatomicalConfig.HO_cort_prob_file;
AnatomicalEval.AtlasFiles.HO_sub_prob = AnatomicalConfig.HO_sub_prob_file;
AnatomicalEval.AtlasFiles.Cerebellum_prob = AnatomicalConfig.Cerebellum_prob_file;
AnatomicalEval.AtlasFiles.Yeo7 = Yeo7_file;

AnatomicalEval.CoordinateInfo = CoordinateInfo;
AnatomicalEval.GeometryDiagnostics = GeometryDiagnostics;
AnatomicalEval.OverlapQuantiles = OverlapQuantileTable;
AnatomicalEval.HO_SubLabels = sub_labels;

AnatomicalEval.Features.Main = T_anatomy;
AnatomicalEval.Features.ReviewSorted = T_anatomy_review;

AnatomicalEval.Yeo7.Labels = AnatomicalConfig.Yeo7Labels;
AnatomicalEval.Yeo7.ActivationFracTotal = Yeo7ActivationFracTotal;
AnatomicalEval.Yeo7.EnergyFracTotal = Yeo7EnergyFracTotal;
AnatomicalEval.Yeo7.ActivationFracWithinYeo = Yeo7ActivationFracWithinYeo;
AnatomicalEval.Yeo7.EnergyFracWithinYeo = Yeo7EnergyFracWithinYeo;

AnatomicalEval.Yeo7.DominantNetwork_Energy = DominantYeo7Network_Energy;
AnatomicalEval.Yeo7.DominantEnergyFracTotal_EnergyLabel = DominantYeo7EnergyFracTotal_EnergyLabel;
AnatomicalEval.Yeo7.DominantEnergyFracWithinYeo_EnergyLabel = DominantYeo7EnergyFracWithinYeo_EnergyLabel;
AnatomicalEval.Yeo7.DominantActivationFracTotal_EnergyLabel = DominantYeo7ActivationFracTotal_EnergyLabel;
AnatomicalEval.Yeo7.DominantActivationFracWithinYeo_EnergyLabel = DominantYeo7ActivationFracWithinYeo_EnergyLabel;

AnatomicalEval.Yeo7.DominantNetwork_Activation = DominantYeo7Network_Activation;
AnatomicalEval.Yeo7.DominantActivationFracTotal_ActivationLabel = DominantYeo7ActivationFracTotal_ActivationLabel;
AnatomicalEval.Yeo7.DominantActivationFracWithinYeo_ActivationLabel = DominantYeo7ActivationFracWithinYeo_ActivationLabel;
AnatomicalEval.Yeo7.DominantEnergyFracTotal_ActivationLabel = DominantYeo7EnergyFracTotal_ActivationLabel;
AnatomicalEval.Yeo7.DominantEnergyFracWithinYeo_ActivationLabel = DominantYeo7EnergyFracWithinYeo_ActivationLabel;

AnatomicalEval.Yeo7.CoverageActivationFrac = Yeo7CoverageActivationFrac;
AnatomicalEval.Yeo7.CoverageEnergyFrac = Yeo7CoverageEnergyFrac;

AnatomicalEval.Yeo7.Tables.ActivationTotal = T_yeo7_activation_total;
AnatomicalEval.Yeo7.Tables.EnergyTotal = T_yeo7_energy_total;
AnatomicalEval.Yeo7.Tables.ActivationWithinYeo = T_yeo7_activation_within;
AnatomicalEval.Yeo7.Tables.EnergyWithinYeo = T_yeo7_energy_within;

AnatomicalEval.AllenDomains.Labels = AnatomicalConfig.AllenDomainLabels;
AnatomicalEval.AllenDomains.Abbrev = AnatomicalConfig.AllenDomainAbbrev;
AnatomicalEval.AllenDomains.ActivationFracTotal = AllenDomainActivationFracTotal;
AnatomicalEval.AllenDomains.EnergyFracTotal = AllenDomainEnergyFracTotal;
AnatomicalEval.AllenDomains.ActivationFracWithinDomain = AllenDomainActivationFracWithinDomain;
AnatomicalEval.AllenDomains.EnergyFracWithinDomain = AllenDomainEnergyFracWithinDomain;

AnatomicalEval.AllenDomains.DominantDomain_Energy = DominantAllenDomain_Energy;
AnatomicalEval.AllenDomains.DominantEnergyFracTotal_EnergyLabel = DominantAllenDomainEnergyFracTotal_EnergyLabel;
AnatomicalEval.AllenDomains.DominantEnergyFracWithinDomain_EnergyLabel = DominantAllenDomainEnergyFracWithinDomain_EnergyLabel;
AnatomicalEval.AllenDomains.DominantActivationFracTotal_EnergyLabel = DominantAllenDomainActivationFracTotal_EnergyLabel;
AnatomicalEval.AllenDomains.DominantActivationFracWithinDomain_EnergyLabel = DominantAllenDomainActivationFracWithinDomain_EnergyLabel;

AnatomicalEval.AllenDomains.DominantDomain_Activation = DominantAllenDomain_Activation;
AnatomicalEval.AllenDomains.DominantActivationFracTotal_ActivationLabel = DominantAllenDomainActivationFracTotal_ActivationLabel;
AnatomicalEval.AllenDomains.DominantActivationFracWithinDomain_ActivationLabel = DominantAllenDomainActivationFracWithinDomain_ActivationLabel;
AnatomicalEval.AllenDomains.DominantEnergyFracTotal_ActivationLabel = DominantAllenDomainEnergyFracTotal_ActivationLabel;
AnatomicalEval.AllenDomains.DominantEnergyFracWithinDomain_ActivationLabel = DominantAllenDomainEnergyFracWithinDomain_ActivationLabel;

AnatomicalEval.AllenDomains.CoverageActivationFrac = AllenDomainCoverageActivationFrac;
AnatomicalEval.AllenDomains.CoverageEnergyFrac = AllenDomainCoverageEnergyFrac;

AnatomicalEval.AllenDomains.Tables.ActivationTotal = T_allen_domain_activation_total;
AnatomicalEval.AllenDomains.Tables.EnergyTotal = T_allen_domain_energy_total;
AnatomicalEval.AllenDomains.Tables.ActivationWithinDomain = T_allen_domain_activation_within;
AnatomicalEval.AllenDomains.Tables.EnergyWithinDomain = T_allen_domain_energy_within;

AnatomicalEval.Tables.Anatomy = T_anatomy;
AnatomicalEval.Tables.ReviewSorted = T_anatomy_review;

AnatomicalEval.Tables.Yeo7_EnergyTotal = T_yeo7_energy_total;
AnatomicalEval.Tables.Yeo7_ActivationTotal = T_yeo7_activation_total;
AnatomicalEval.Tables.Yeo7_EnergyWithin = T_yeo7_energy_within;
AnatomicalEval.Tables.Yeo7_ActivationWithin = T_yeo7_activation_within;

AnatomicalEval.Tables.AllenDomain_EnergyTotal = T_allen_domain_energy_total;
AnatomicalEval.Tables.AllenDomain_ActivationTotal = T_allen_domain_activation_total;
AnatomicalEval.Tables.AllenDomain_EnergyWithin = T_allen_domain_energy_within;
AnatomicalEval.Tables.AllenDomain_ActivationWithin = T_allen_domain_activation_within;

AnatomicalEval.Notes = [
    "Harvard-Oxford cortical/subcortical probabilistic atlases are used for cortex, subcortical gray, brainstem, ventricles, and cerebral white matter."
    "FSL Cerebellum MNIfnirt probabilistic atlas is used for cerebellum; cerebellum is not taken from Harvard-Oxford."
    "Yeo 7-network atlas is used only as a functional-domain diagnostic."
    "Yeo 7 outputs include both energy-based and activation/support-based dominant network assignments."
    "Allen-style domains use broad ICN groups: subcortical, auditory, sensorimotor, visual, cognitive control, default mode, and cerebellar."
    "Allen-style domains are heuristic anatomical/functional overlap domains, not NeuroMark-template correlation labels."
    "Coordinate-derived posterior/inferior/brainstem-like flags are rough MNI review flags."
    "AnatomicalReviewFlag should trigger review, not automatic rejection."
];

fprintf('\nTop anatomical review-flagged components:\n');
disp(T_anatomy_review(1:min(30,height(T_anatomy_review)), :));

fprintf('\nAnatomical review flag counts:\n');
disp(groupcounts(T_anatomy, 'AnatomicalReviewFlag'));

fprintf('\nAnatomical profile counts:\n');
disp(groupcounts(T_anatomy, 'AnatomicalProfile'));

fprintf('\nDominant anatomical region counts:\n');
disp(groupcounts(T_anatomy, 'DominantAnatomicalRegion'));

fprintf('\nDominant Allen-style domain counts, energy-based:\n');
disp(groupcounts(T_anatomy, 'DominantAllenDomain_Energy'));

fprintf('\nDominant Allen-style domain counts, activation/support-based:\n');
disp(groupcounts(T_anatomy, 'DominantAllenDomain_Activation'));

fprintf('\nAnatomical and functional localization complete.\n');

end

% ============================================================
% Local functions
% ============================================================

function frac = mask_coverage(func_mask, atlas)
    if isempty(atlas) || nnz(func_mask) == 0
        frac = NaN;
        return;
    end
    if ndims(atlas) > 3
        atlas_support = any(atlas > 0, 4);
    else
        atlas_support = atlas > 0;
    end
    frac = nnz(func_mask & atlas_support) / nnz(func_mask);
end

function frac = atlas_inside_mask(func_mask, atlas)
    if isempty(atlas)
        frac = NaN;
        return;
    end
    if ndims(atlas) > 3
        atlas_support = any(atlas > 0, 4);
    else
        atlas_support = atlas > 0;
    end
    n_atlas = nnz(atlas_support);
    if n_atlas == 0
        frac = NaN;
    else
        frac = nnz(func_mask & atlas_support) / n_atlas;
    end
end

function atlas = load_prob_atlas_optional(filename, ref_size, atlas_name)

    if isempty(filename) || exist(filename, 'file') ~= 2
        warning('%s not found: %s', atlas_name, filename);
        atlas = [];
        return;
    end

    % Use single precision to avoid out-of-memory errors.
    % Probability maps do not need double precision.
    atlas = single(niftiread(filename));

    if ndims(atlas) == 3
        atlas = reshape(atlas, size(atlas,1), size(atlas,2), size(atlas,3), 1);
    end

    atlas_size = [size(atlas,1), size(atlas,2), size(atlas,3)];

    if ~isequal(atlas_size, ref_size)
        error('%s dimensions do not match component space.', atlas_name);
    end

    mx = max(atlas(:));

    % Some FSL probability atlases are stored as 0-100 rather than 0-1.
    if mx > 1.5
        atlas = atlas ./ single(100);
    end

    atlas(atlas < 0) = 0;
    atlas(atlas > 1) = 1;

    fprintf('Loaded %s: %s\n', atlas_name, filename);

end

function atlas = load_label_atlas_optional(filename, ref_size, atlas_name)

    if isempty(filename) || exist(filename, 'file') ~= 2
        atlas = [];
        return;
    end

    % Labels are integers, so double precision is unnecessary.
    atlas = niftiread(filename);

    if ndims(atlas) > 3
        atlas = squeeze(atlas(:,:,:,1));
    end

    atlas_size = [size(atlas,1), size(atlas,2), size(atlas,3)];

    if ~isequal(atlas_size, ref_size)
        error('%s dimensions do not match component space.', atlas_name);
    end

    atlas = uint16(round(atlas));

    fprintf('Loaded %s: %s\n', atlas_name, filename);

end

function filename = first_existing_file(candidates)

    filename = '';

    for i = 1:numel(candidates)
        if exist(candidates{i}, 'file') == 2
            filename = candidates{i};
            return;
        end
    end

end

function broad_prob = make_broad_prob(prob4, idx, ref_size)

    if isempty(prob4)
        broad_prob = [];
        return;
    end

    if isempty(idx) || ~any(idx)
        broad_prob = zeros(ref_size, 'single');
        return;
    end

    % Keep broad probability maps in single precision.
    broad_prob = min(sum(prob4(:,:,:,idx), 4), single(1));

end

function [act_frac, energy_frac] = soft_prob_fractions(prob_map, active, energy_vol)

    if isempty(prob_map)
        act_frac = NaN;
        energy_frac = NaN;
        return;
    end

    n_active = nnz(active);

    if n_active == 0
        act_frac = NaN;
        energy_frac = NaN;
        return;
    end

    p = prob_map(active);
    e = energy_vol(active);

    act_frac = sum(p) / n_active;
    energy_frac = sum(e .* p) / (sum(e) + eps);

end

function [act_frac, energy_frac] = binary_mask_fractions(mask, active, energy_vol)

    if isempty(mask)
        act_frac = NaN;
        energy_frac = NaN;
        return;
    end

    n_active = nnz(active);

    if n_active == 0
        act_frac = NaN;
        energy_frac = NaN;
        return;
    end

    active_in_mask = active & mask;

    act_frac = nnz(active_in_mask) / n_active;
    energy_frac = sum(energy_vol(active_in_mask)) / (sum(energy_vol(active)) + eps);

end

function [Coord, Info] = make_coordinate_maps(ref_size, header_info, AnatomicalConfig)

    Coord = struct();
    Info = struct();

    Coord.X = [];
    Coord.Y = [];
    Coord.Z = [];

    Info.Available = false;
    Info.Source = "unavailable";

    nx = ref_size(1);
    ny = ref_size(2);
    nz = ref_size(3);

    if ~isempty(AnatomicalConfig.manual_mni_affine)

        A = AnatomicalConfig.manual_mni_affine;

        [I,J,K] = ndgrid(0:nx-1, 0:ny-1, 0:nz-1);
        ijk = [I(:)'; J(:)'; K(:)'; ones(1,numel(I))];

        xyz = A * ijk;

        Coord.X = reshape(xyz(1,:), ref_size);
        Coord.Y = reshape(xyz(2,:), ref_size);
        Coord.Z = reshape(xyz(3,:), ref_size);

        Info.Available = true;
        Info.Source = "manual_mni_affine";
        Info.Affine = A;

        return;

    end

    has_transform = isstruct(header_info) && isfield(header_info, 'Transform');
    has_transform_T = false;
    if has_transform
        transform_value = header_info.Transform;
        has_transform_T = ...
            (isstruct(transform_value) && isfield(transform_value, 'T')) || ...
            (isobject(transform_value) && isprop(transform_value, 'T'));
    end

    if has_transform_T && ~isempty(header_info.Transform.T)

        T = header_info.Transform.T;

        % NIfTI qform/sform matrices map zero-based voxel indices to world
        % coordinates. MATLAB stores the matrix in affine3d's postmultiply
        % convention but does not change that index origin. Using 1:n here
        % would displace every coordinate-derived mask by one voxel.
        [I,J,K] = ndgrid(0:nx-1, 0:ny-1, 0:nz-1);
        ijk = [I(:), J(:), K(:), ones(numel(I),1)];

        xyz = ijk * T;

        Coord.X = reshape(xyz(:,1), ref_size);
        Coord.Y = reshape(xyz(:,2), ref_size);
        Coord.Z = reshape(xyz(:,3), ref_size);

        Info.Available = true;
        Info.Source = "NIfTI Transform.T (zero-based indices)";
        Info.Affine = T;

        return;

    end

    % GIFT/icatb_read_data commonly returns an SPM-style header whose
    % voxel-to-world transform is stored in .mat. SPM uses one-based voxel
    % indices and column-vector multiplication.
    if isstruct(header_info) && isfield(header_info, 'mat') && ...
            ~isempty(header_info(1).mat)

        A = double(header_info(1).mat);
        if ~isequal(size(A), [4 4]) || any(~isfinite(A(:)))
            warning('COMPASS:InvalidHeaderAffine', ...
                'HInfo_data.mat is not a finite 4-by-4 affine.');
            return;
        end

        % GIFT/SPM .mat affines map MATLAB's one-based voxel indices to
        % world space. Unlike a raw NIfTI qform/sform, the translation has
        % already been shifted by one voxel for this convention.
        [I,J,K] = ndgrid(1:nx, 1:ny, 1:nz);
        ijk = [I(:)'; J(:)'; K(:)'; ones(1,numel(I))];
        xyz = A * ijk;

        Coord.X = reshape(xyz(1,:), ref_size);
        Coord.Y = reshape(xyz(2,:), ref_size);
        Coord.Z = reshape(xyz(3,:), ref_size);

        Info.Available = true;
        Info.Source = "HInfo_data.mat";
        Info.Affine = A;

        return;
    end

end


function AllenDomainProb = build_allen_domain_probability_maps( ...
    ref_size, HO_cort_prob, HO_CortProbLabels, HO_sub_prob, HO_SubProbLabels, ...
    Yeo7, Yeo7Labels, SubcorticalGrayProb, BrainstemProb, CerebellumProb, AnatomicalConfig)
%BUILD_ALLEN_DOMAIN_PROBABILITY_MAPS
% Builds broad Allen-style / NeuroMark-style ICN domain probability maps.
%
% Output:
%   AllenDomainProb: X x Y x Z x 7 single array.
%
% Domain order:
%   1 Subcortical
%   2 Auditory
%   3 Sensorimotor
%   4 Visual
%   5 Cognitive Control
%   6 Default Mode
%   7 Cerebellar

    nDom = numel(AnatomicalConfig.AllenDomainLabels);
    AllenDomainProb = zeros([ref_size nDom], 'single');

    % ------------------------------------------------------------
    % Subcortical domain
    % ------------------------------------------------------------
    % Prefer core basal-ganglia/thalamic/accumbens support, excluding
    % hippocampus/amygdala by default because these are not cleanly the same
    % as the Allen/NeuroMark subcortical ICN group.

    SubcorticalCoreProb = [];

    if ~isempty(HO_sub_prob) && ~isempty(HO_SubProbLabels)

        sub_labels_lower = lower(strtrim(string(HO_SubProbLabels(:))));

        core_sub_idx = ...
            contains(sub_labels_lower, "thalamus") | ...
            contains(sub_labels_lower, "caudate") | ...
            contains(sub_labels_lower, "putamen") | ...
            contains(sub_labels_lower, "pallidum") | ...
            contains(sub_labels_lower, "accumbens");

        SubcorticalCoreProb = make_broad_prob(HO_sub_prob, core_sub_idx, ref_size);

    elseif ~isempty(SubcorticalGrayProb)

        SubcorticalCoreProb = SubcorticalGrayProb;

    end

    sub_maps = {};
    if ~isempty(SubcorticalCoreProb)
        sub_maps{end+1} = SubcorticalCoreProb;
    end

    if isfield(AnatomicalConfig, 'include_brainstem_in_allen_subcortical') && ...
            AnatomicalConfig.include_brainstem_in_allen_subcortical && ...
            ~isempty(BrainstemProb)
        sub_maps{end+1} = BrainstemProb;
    end

    AllenDomainProb(:,:,:,1) = combine_prob_maps(ref_size, sub_maps);

    % ------------------------------------------------------------
    % Auditory domain
    % ------------------------------------------------------------
    % Heschl/planum/STG support approximates the Allen auditory group.

    auditory_patterns = [
        "heschl"
        "planum temporale"
        "planum polare"
        "superior temporal gyrus"
        "central opercular"
        "parietal operculum"
    ];

    AuditoryProb = ho_prob_by_patterns(HO_cort_prob, HO_CortProbLabels, auditory_patterns, ref_size);
    AllenDomainProb(:,:,:,2) = AuditoryProb;

    % ------------------------------------------------------------
    % Sensorimotor domain
    % ------------------------------------------------------------
    % Union of Yeo somatomotor and sensorimotor anatomical regions.

    sm_maps = {};

    YeoSomatomotorProb = yeo_label_prob(Yeo7, Yeo7Labels, "Somatomotor", ref_size);
    if ~isempty(YeoSomatomotorProb)
        sm_maps{end+1} = YeoSomatomotorProb;
    end

    sm_patterns = [
        "precentral"
        "postcentral"
        "juxtapositional"
        "supplementary"
        "central opercular"
        "parietal operculum"
    ];

    SM_HO_Prob = ho_prob_by_patterns(HO_cort_prob, HO_CortProbLabels, sm_patterns, ref_size);
    if ~isempty(SM_HO_Prob)
        sm_maps{end+1} = SM_HO_Prob;
    end

    AllenDomainProb(:,:,:,3) = combine_prob_maps(ref_size, sm_maps);

    % ------------------------------------------------------------
    % Visual domain
    % ------------------------------------------------------------
    % Union of Yeo visual and occipital/visual anatomical regions.

    vis_maps = {};

    YeoVisualProb = yeo_label_prob(Yeo7, Yeo7Labels, "Visual", ref_size);
    if ~isempty(YeoVisualProb)
        vis_maps{end+1} = YeoVisualProb;
    end

    vis_patterns = [
        "occipital"
        "intracalcarine"
        "supracalcarine"
        "cuneal"
        "lingual"
        "fusiform"
    ];

    VIS_HO_Prob = ho_prob_by_patterns(HO_cort_prob, HO_CortProbLabels, vis_patterns, ref_size);
    if ~isempty(VIS_HO_Prob)
        vis_maps{end+1} = VIS_HO_Prob;
    end

    AllenDomainProb(:,:,:,4) = combine_prob_maps(ref_size, vis_maps);

    % ------------------------------------------------------------
    % Cognitive Control domain
    % ------------------------------------------------------------
    % Union of Yeo dorsal attention, ventral attention/salience, and
    % frontoparietal/control, plus broad frontal/parietal/cingulo-opercular
    % anatomical support.

    cc_maps = {};

    YeoDorsalProb = yeo_label_prob(Yeo7, Yeo7Labels, "Dorsal Attention", ref_size);
    YeoVentralProb = yeo_label_prob(Yeo7, Yeo7Labels, "Ventral Attention / Salience", ref_size);
    YeoFPCProb = yeo_label_prob(Yeo7, Yeo7Labels, "Frontoparietal / Control", ref_size);

    if ~isempty(YeoDorsalProb); cc_maps{end+1} = YeoDorsalProb; end
    if ~isempty(YeoVentralProb); cc_maps{end+1} = YeoVentralProb; end
    if ~isempty(YeoFPCProb); cc_maps{end+1} = YeoFPCProb; end

    cc_patterns = [
        "superior frontal"
        "middle frontal"
        "inferior frontal"
        "frontal pole"
        "frontal operculum"
        "insular"
        "anterior cingulate"
        "paracingulate"
        "superior parietal"
        "supramarginal"
    ];

    CC_HO_Prob = ho_prob_by_patterns(HO_cort_prob, HO_CortProbLabels, cc_patterns, ref_size);
    if ~isempty(CC_HO_Prob)
        cc_maps{end+1} = CC_HO_Prob;
    end

    AllenDomainProb(:,:,:,5) = combine_prob_maps(ref_size, cc_maps);

    % ------------------------------------------------------------
    % Default Mode domain
    % ------------------------------------------------------------
    % Union of Yeo default mode and classic midline/parietal/temporal
    % DM-like anatomical support.

    dm_maps = {};

    YeoDefaultProb = yeo_label_prob(Yeo7, Yeo7Labels, "Default Mode", ref_size);
    if ~isempty(YeoDefaultProb)
        dm_maps{end+1} = YeoDefaultProb;
    end

    dm_patterns = [
        "frontal medial"
        "posterior cingulate"
        "precune"
        "angular"
        "parahippocampal"
        "temporal pole"
        "middle temporal"
        "inferior temporal"
    ];

    DM_HO_Prob = ho_prob_by_patterns(HO_cort_prob, HO_CortProbLabels, dm_patterns, ref_size);
    if ~isempty(DM_HO_Prob)
        dm_maps{end+1} = DM_HO_Prob;
    end

    AllenDomainProb(:,:,:,6) = combine_prob_maps(ref_size, dm_maps);

    % ------------------------------------------------------------
    % Cerebellar domain
    % ------------------------------------------------------------

    if ~isempty(CerebellumProb)
        AllenDomainProb(:,:,:,7) = single(CerebellumProb);
    end

    % Clamp to [0,1].
    AllenDomainProb(AllenDomainProb < 0) = 0;
    AllenDomainProb(AllenDomainProb > 1) = 1;

    fprintf('Built Allen-style domain probability maps: SC, AUD, SM, VIS, CC, DM, CB.\n');

end

function prob = ho_prob_by_patterns(prob4, labels, patterns, ref_size)
%HO_PROB_BY_PATTERNS
% Creates a broad probability map from a probabilistic atlas by selecting
% atlas volumes whose labels contain any of the requested patterns.

    if isempty(prob4) || isempty(labels)
        prob = [];
        return;
    end

    labels = lower(strtrim(string(labels(:))));
    patterns = lower(strtrim(string(patterns(:))));

    idx = false(numel(labels), 1);

    for p = 1:numel(patterns)
        idx = idx | contains(labels, patterns(p));
    end

    nVol = size(prob4, 4);

    if numel(idx) ~= nVol
        warning('HO cortical label count (%d) does not match atlas volume count (%d). Returning empty domain map.', numel(idx), nVol);
        prob = zeros(ref_size, 'single');
        return;
    end

    prob = make_broad_prob(prob4, idx, ref_size);

end

function prob = yeo_label_prob(label_atlas, labels, target_label, ref_size)
%YEO_LABEL_PROB
% Converts a Yeo integer label into a single precision binary probability map.

    if isempty(label_atlas) || isempty(labels)
        prob = [];
        return;
    end

    labels = string(labels(:));
    target_label = string(target_label);

    idx = find(labels == target_label, 1);

    if isempty(idx)
        prob = [];
        return;
    end

    prob = single(label_atlas == idx);

    if ~isequal(size(prob), ref_size)
        error('Yeo label probability map dimensions do not match ref_size.');
    end

end

function out = combine_prob_maps(ref_size, maps)
%COMBINE_PROB_MAPS
% Combines overlapping probability/binary maps using union-like max.

    out = zeros(ref_size, 'single');

    if isempty(maps)
        return;
    end

    for i = 1:numel(maps)
        m = maps{i};
        if isempty(m)
            continue;
        end
        if ~isequal(size(m), ref_size)
            error('Domain map dimensions do not match ref_size.');
        end
        out = max(out, single(m));
    end

    out(out < 0) = 0;
    out(out > 1) = 1;

end

function [act_total, energy_total, act_within, energy_within, ...
          coverage_act, coverage_energy, ...
          dom_label_energy, dom_idx_energy, ...
          dom_label_activation, dom_idx_activation] = ...
    compute_prob_domain_overlap_dual(prob4, labels, active, energy_vol, ...
                                     min_dom_act, min_dom_energy)
%COMPUTE_PROB_DOMAIN_OVERLAP_DUAL
% Computes soft overlap between a component's active support and a set of
% probability domain maps. Supports both energy-based and activation-based
% dominant domain assignment.

    labels = string(labels(:));
    n_labels = numel(labels);

    act_total = NaN(1,n_labels);
    energy_total = NaN(1,n_labels);
    act_within = NaN(1,n_labels);
    energy_within = NaN(1,n_labels);

    coverage_act = NaN;
    coverage_energy = NaN;

    dom_label_energy = "unavailable";
    dom_label_activation = "unavailable";

    dom_idx_energy = NaN;
    dom_idx_activation = NaN;

    if isempty(prob4)
        return;
    end

    n_active = nnz(active);

    if n_active == 0
        return;
    end

    active_energy_sum = sum(energy_vol(active)) + eps;

    domain_union_prob = max(prob4, [], 4);
    domain_union_prob(domain_union_prob < 0) = 0;
    domain_union_prob(domain_union_prob > 1) = 1;

    p_union_active = domain_union_prob(active);
    e_active = energy_vol(active);

    coverage_act = sum(p_union_active) / n_active;
    coverage_energy = sum(e_active .* double(p_union_active)) / active_energy_sum;

    covered_act_denom = sum(p_union_active) + eps;
    covered_energy_denom = sum(e_active .* double(p_union_active)) + eps;

    for k = 1:n_labels

        p_k = prob4(:,:,:,k);
        p_active = p_k(active);

        p_active(p_active < 0) = 0;
        p_active(p_active > 1) = 1;

        act_total(k) = sum(p_active) / n_active;
        energy_total(k) = sum(e_active .* double(p_active)) / active_energy_sum;

        act_within(k) = sum(p_active) / covered_act_denom;
        energy_within(k) = sum(e_active .* double(p_active)) / covered_energy_denom;

    end

    % Energy-based dominant domain:
    [max_energy_total, idx_energy] = max(energy_total);

    if isfinite(max_energy_total) && max_energy_total >= min_dom_energy
        dom_idx_energy = idx_energy;
        dom_label_energy = labels(idx_energy);
    else
        dom_label_energy = "low/no Allen-domain energy coverage";
    end

    % Activation/support-based dominant domain:
    [max_act_total, idx_act] = max(act_total);

    if isfinite(max_act_total) && max_act_total >= min_dom_act
        dom_idx_activation = idx_act;
        dom_label_activation = labels(idx_act);
    else
        dom_label_activation = "low/no Allen-domain activation coverage";
    end

end


function [act_total, energy_total, act_within, energy_within, ...
          coverage_act, coverage_energy, ...
          dom_label_energy, dom_idx_energy, ...
          dom_label_activation, dom_idx_activation] = ...
    compute_label_domain_overlap_dual(label_atlas, labels, active, energy_vol, ...
                                      min_dom_act, min_dom_energy)

    labels = string(labels(:));
    n_labels = numel(labels);

    act_total = NaN(1,n_labels);
    energy_total = NaN(1,n_labels);
    act_within = NaN(1,n_labels);
    energy_within = NaN(1,n_labels);

    coverage_act = NaN;
    coverage_energy = NaN;

    dom_label_energy = "unavailable";
    dom_label_activation = "unavailable";

    dom_idx_energy = NaN;
    dom_idx_activation = NaN;

    n_active = nnz(active);

    if n_active == 0
        return;
    end

    active_energy_sum = sum(energy_vol(active)) + eps;

    % Voxels that are active and fall inside any Yeo network.
    covered = active & label_atlas > 0;

    coverage_act = nnz(covered) / n_active;
    coverage_energy = sum(energy_vol(covered)) / active_energy_sum;

    covered_energy_sum = sum(energy_vol(covered)) + eps;
    n_covered = nnz(covered);

    for k = 1:n_labels

        mask_k = active & label_atlas == k;

        % Total fractions: relative to entire active component support.
        act_total(k) = nnz(mask_k) / n_active;
        energy_total(k) = sum(energy_vol(mask_k)) / active_energy_sum;

        % Within-Yeo fractions: relative only to active voxels covered by Yeo.
        if n_covered > 0
            act_within(k) = nnz(mask_k) / n_covered;
            energy_within(k) = sum(energy_vol(mask_k)) / covered_energy_sum;
        end
    end

    % Energy-based dominant label:
    % pick the Yeo network with largest fraction of total component energy.
    [max_energy_total, idx_energy] = max(energy_total);

    if isfinite(max_energy_total) && max_energy_total >= min_dom_energy
        dom_idx_energy = idx_energy;
        dom_label_energy = labels(idx_energy);
    else
        dom_label_energy = "low/no Yeo energy coverage";
    end

    % Activation/support-based dominant label:
    % pick the Yeo network with largest fraction of active voxels.
    [max_act_total, idx_act] = max(act_total);

    if isfinite(max_act_total) && max_act_total >= min_dom_act
        dom_idx_activation = idx_act;
        dom_label_activation = labels(idx_act);
    else
        dom_label_activation = "low/no Yeo activation coverage";
    end

end

