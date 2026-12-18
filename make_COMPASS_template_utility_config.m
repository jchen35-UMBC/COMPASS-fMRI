function C = make_COMPASS_template_utility_config(environment)
%MAKE_COMPASS_TEMPLATE_UTILITY_CONFIG Configuration for the template-use case.
%
% The source selection is frozen from GSP ERBM before any BSNIP2 target
% result is examined.  Values in this file are analysis decisions and are
% saved with the frozen manifest so that later runs are auditable.

if nargin < 1 || isempty(environment)
    environment = make_COMPASS_environment();
end
paths = make_COMPASS_analysis_paths(environment.OutputRoot);
mlspRoot = environment.DataRoot;

C = struct();
C.SchemaVersion = "COMPASS-template-utility-v3";
C.SourceRun = "GSP_ERBM";
C.TargetRuns = ["BSNIP2_ERBM","BSNIP2_InfoMax"];
C.MinEvaluationVoxels = 1000;
C.AffineTolerance = 1e-4;
C.PixelDimensionTolerance = 1e-5;
C.PrimaryMaskMode = "six-run-neuromark-support";
C.ForceOverwriteFrozenManifest = false;

C.OutputRoot = paths.TemplateUtility;
C.BankDirectory = paths.TemplateBanks;
C.BlindComparisonDirectory = paths.TemplateBlindComparison;
C.BatchDirectory = paths.TemplateMOOICARBatches;
C.LocalMOOICARResultRoot = paths.TemplateMOOICARResults;
C.MOOICAREvaluationDirectory = paths.TemplateMOOICAREvaluation;

C.NeuromarkNifti = environment.NeuromarkNifti;
C.NeuromarkMembership = environment.NeuromarkMembership;
C.BSNIP2ParameterFile = fullfile(mlspRoot,"Output_BSNIP_All_ERBM", ...
    "ALL_ERBM_ica_parameter_info.mat");
C.BSNIP2MaskFile = fullfile(mlspRoot,"Output_BSNIP_All_ERBM", ...
    "ALL_ERBMMask.nii");
C.LocalBSNIP2DataRoot = fullfile(mlspRoot,"BSNIP2_295HC", ...
    "BSNIP2_295HC");

% Primary banks answer the direct selected-versus-not-retained question.
C.PrimaryBankNames = ["COMPASS_Selected","COMPASS_NotRetained","Neuromark"];

% Cluster paths are written into generated GIFT batch files.  Copy the
% files listed in transfer_manifest.csv to these locations before running.
C.Cluster.Root = string(environment.ClusterRoot);
C.Cluster.BankDirectory = C.Cluster.Root + "/TemplateBanks";
C.Cluster.InputDirectory = C.Cluster.Root + "/Inputs";
C.Cluster.OutputDirectory = C.Cluster.Root + "/MOOICARResults";
C.Cluster.MaskFile = C.Cluster.InputDirectory + "/ALL_ERBMMask.nii";

C.MOOICAR.TR = 2.00;
C.MOOICAR.PreprocType = 1; % remove mean per time point
C.MOOICAR.ScaleType = 2;   % scale outputs to z scores
C.MOOICAR.ParallelMode = "parallel";
C.MOOICAR.NumWorkers = 4;
C.MOOICAR.DummyScans = 0;
C.MOOICAR.SmokeTestSubjects = 4;

end
