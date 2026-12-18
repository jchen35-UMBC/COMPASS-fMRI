function P = make_COMPASS_perturbation_config()
%MAKE_COMPASS_PERTURBATION_CONFIG Defaults for isolated perturbation tests.
%
% The perturbation workflow never overwrites source ICA files or saved
% COMPASS results.  All outputs are written beneath P.Output.SaveDirectory.

P = struct();
P.SchemaVersion = "2.0";

% Run and pillar-specific component selection.  Spatial and temporal
% perturbations intentionally use separate baseline cohorts so a temporal
% trajectory cannot begin from an already-imperfect temporal tier merely
% because that component was suitable for the spatial experiment.
P.RunKey = "GSP_ERBM";
P.Selection = struct();
P.Selection.Spatial = struct();
P.Selection.Spatial.ComponentIDs = [];
P.Selection.Spatial.PriorityClasses = "A";
P.Selection.Spatial.RequireTissueTierMax = Inf;
P.Selection.Spatial.RequireSpatialTierMax = 2;
P.Selection.Spatial.RequireTemporalTierMax = Inf;
P.Selection.Spatial.MaxComponents = 10;
P.Selection.Temporal = struct();
P.Selection.Temporal.ComponentIDs = [];
P.Selection.Temporal.PriorityClasses = "A";
P.Selection.Temporal.RequireTissueTierMax = Inf;
P.Selection.Temporal.RequireSpatialTierMax = Inf;
P.Selection.Temporal.RequireTemporalTierMax = 1;
P.Selection.Temporal.MaxComponents = 10;
P.Selection.Tissue = struct();
P.Selection.Tissue.ComponentIDs = [];
P.Selection.Tissue.PriorityClasses = "A";
P.Selection.Tissue.RequireTissueTierMax = 1;
P.Selection.Tissue.RequireSpatialTierMax = 2;
P.Selection.Tissue.RequireTemporalTierMax = Inf;
P.Selection.Tissue.MaxComponents = 10;

% Reproducibility.  Five deterministic fragment placements provide a
% placement-sensitivity analysis while preserving exact rerun behavior.
P.RandomSeed = 20260924;
P.Replicates = struct('Spatial',5,'Temporal',5,'Tissue',1);

% Spatial Gaussian fragmentation uses a cortical-GM placement rule and,
% within a component/replicate, fixed fragment centers and signs.
spatialCommon = struct();
spatialCommon.NumFragments = 24;
spatialCommon.FWHMmm = 6;
spatialCommon.ExclusionRadiusMM = 12;
spatialCommon.MinimumCenterDistanceMM = 12;
spatialCommon.GaussianTruncationSigma = 3;
spatialCommon.CortexProbabilityThreshold = 0.25;
spatialCommon.CoreZThreshold = 1.96;

% Primary controlled test: progressively relocate energy from the original
% top-two suprathreshold morphology clusters into separated cortical-GM
% fragments. The source core follows the same functional-mask support used
% by SpatialEval; the destination remains anatomically constrained.
% The spatial map is recentered and rescaled after redistribution so its
% functional-mask mean and centered L2 energy match the baseline map.
P.SpatialRedistribution = spatialCommon;
P.SpatialRedistribution.Enabled = true;
P.SpatialRedistribution.Name = ...
    "spatial.gaussian_fragmentation_redistribution";
P.SpatialRedistribution.Mode = "redistribution";
P.SpatialRedistribution.Doses = ...
    [0 0.025 0.05 0.10 0.20 0.40 0.60 0.80 1.00];
P.SpatialRedistribution.DoseLabel = ...
    "Redistributed core energy fraction";

% Temporal additive-outlier trajectory.  Locations and signs are fixed
% within a component/replicate; only the amplitude changes.
P.Temporal = struct();
P.Temporal.Enabled = true;
P.Temporal.Name = "temporal.additive_outlier";
P.Temporal.SpikeFraction = 0.05;
P.Temporal.AmplitudesSD = [0 1 2 2.5 3 3.5 4 5 6 8];
P.Temporal.MinimumSpikeSeparation = 2;

% Tissue/artifact redistribution. A requested fraction of the component's
% absolute mass in signal-only voxels is removed and spread uniformly over
% all functional-mask voxels outside the COMPASS signal union. No net
% absolute mass is deliberately added, and local baseline signs prevent
% arbitrary sign reversals. Full evaluation measures any genuine collateral
% spatial/anatomical effects of the altered map.
P.Tissue = struct();
P.Tissue.Enabled = true;
P.Tissue.Name = "tissue.broad_nonsignal_redistribution";
P.Tissue.RedistributionFractions = ...
    [0 0.05 0.10 0.20 0.30 0.40 0.50 0.60 0.75 0.90];
P.Tissue.DoseLabel = "Fraction of signal-region absolute mass redistributed";

% Output.  Uncompressed NIfTI is the most direct format for GIFT on
% Windows.  Full-run NIfTIs preserve the original component index but are
% intentionally disabled by default because they are much larger.
P.Output = struct();
analysisPaths = make_COMPASS_analysis_paths();
P.Output.SaveDirectory = analysisPaths.Perturbation;
P.Output.SaveMAT = true;
P.Output.SaveCSV = true;
P.Output.SaveSpatialTrajectoryNifti = true;
P.Output.SaveZScoredTrajectoryNifti = true;
P.Output.SaveIndividualSpatialNiftis = true;
P.Output.SaveFullRunNiftis = false;
P.Output.SaveTemporalTrajectoryMAT = true;
P.Output.SaveTemporalTrajectoryCSV = true;
P.Output.VerifyNiftiRoundTrip = true;
P.Output.ForceOverwrite = false;

P.PrintReport = true;
P.VerboseModuleOutput = false;
end
