%% 1. Generate or load the six primary COMPASS runs

clear; clc;

% Make atlas and module-script discovery independent of MATLAB's previous
% working directory.
DriverDirectory = fileparts(mfilename('fullpath'));
if ~strcmpi(string(pwd),string(DriverDirectory))
    cd(DriverDirectory);
end
COMPASS_Environment = setup_COMPASS();

% Normal use leaves RebuildCOMPASS false. Missing results are generated,
% current results are loaded, and outdated schemas are safely backed up and
% regenerated. Set true only for a deliberate full rebuild of all six runs.
RebuildCOMPASS = false;
COMPASS_AnalysisPaths = make_COMPASS_analysis_paths( ...
    COMPASS_Environment.OutputRoot);

runOpts = struct();
runOpts.ForceOverwrite = RebuildCOMPASS;
runOpts.RecomputeOutdatedResults = true;
runOpts.BackupOutdatedResults = true;
runOpts.ContinueOnError = false;
runOpts.SaveResult = true;
runOpts.WriteStatusFile = true;
runOpts.GenerateAlignmentOverlay = true;
runOpts.Environment = COMPASS_Environment;
runOpts.StatusFile = fullfile( ...
    COMPASS_AnalysisPaths.Root,"COMPASS_Run_Status.csv");

[COMPASS, RunStatus, Catalog] = run_COMPASS_all(runOpts);
disp(RunStatus);
if numel(fieldnames(COMPASS)) ~= 6
    error('COMPASS:IncompleteRunMatrix', ...
        'Expected six completed COMPASS runs, but loaded/generated %d.', ...
        numel(fieldnames(COMPASS)));
end
COMPASS_ReferenceConfig = make_COMPASS_reference_config();
COMPASS_FigureStyle = make_COMPASS_figure_style();
if ~isfolder(COMPASS_AnalysisPaths.Root)
    mkdir(COMPASS_AnalysisPaths.Root);
end
save(fullfile(COMPASS_AnalysisPaths.Root,'COMPASS_run_manifest.mat'), ...
    'RunStatus','Catalog','COMPASS_ReferenceConfig','COMPASS_FigureStyle');

%% 2. Characterize priorities, pillars, issues, and functional domains

if ~exist('COMPASS','var') || numel(fieldnames(COMPASS)) ~= 6
    error('Run Driver section 1 first.');
end

CharacterizationOptions = struct();
CharacterizationOptions.PrintReport = true;
CharacterizationPaths = make_COMPASS_analysis_paths( ...
    COMPASS_Environment.OutputRoot);
CharacterizationOptions.SaveDirectory = ...
    CharacterizationPaths.Characterization;
[COMPASS, COMPASS_CharacterizationSuite] = ...
    run_COMPASS_characterization_suite( ...
    COMPASS,CharacterizationOptions);

% Concise workspace views used by downstream figure sections.
COMPASS_Characterization = ...
    COMPASS_CharacterizationSuite.RunCharacterization;
COMPASS_DomainCharacterization = ...
    COMPASS_CharacterizationSuite.DomainCharacterization;

%% 3. Run the complete reproducibility suite

% Includes spatial correlations/Hungarian matching, matched priority and
% pillar agreement, functional-domain coverage, and COMPASS-versus-
% NeuroMark coverage.
if ~exist('COMPASS','var') || numel(fieldnames(COMPASS)) ~= 6
    error('Run Driver sections 1 and 2 first.');
end

ReproducibilityOptions = struct();
ReproducibilityOptions.PrintReport = true;
ReproducibilityOptions.Environment = COMPASS_Environment;
ReproducibilityOptions.Paths = make_COMPASS_analysis_paths( ...
    COMPASS_Environment.OutputRoot);
[COMPASS, COMPASS_ReproducibilitySuite] = ...
    run_COMPASS_reproducibility_suite( ...
    COMPASS,ReproducibilityOptions);

% Concise workspace views used by figure-generation code.
COMPASS_Reproducibility = COMPASS_ReproducibilitySuite.Spatial;
COMPASS_DomainCoverage = COMPASS_ReproducibilitySuite.DomainCoverage;
COMPASS_NeuromarkCoverage = ...
    COMPASS_ReproducibilitySuite.NeuromarkCoverage;
COMPASS_MatchedAgreement = ...
    COMPASS_ReproducibilitySuite.MatchedAgreement;

%% 4. Run all prespecified threshold ablations and heatmaps

% This includes the fast policy variants and the full abs(z)=1.64 and 2.33
% reruns. It validates the loaded current-schema reference in memory and no
% longer depends on a manually maintained snapshot file.
if ~exist('COMPASS','var') || numel(fieldnames(COMPASS)) ~= 6
    error('Run Driver sections 1 and 2 first.');
end

AblationOptions = struct();
AblationOptions.RunFullZVariants = true;
AblationOptions.PrintReport = true;
COMPASS_Ablation = run_COMPASS_ablation_suite( ...
    COMPASS,AblationOptions);
COMPASS_ThresholdSensitivityWithZ = COMPASS_Ablation.Sensitivity;
COMPASS_ThresholdTransitionFigures = COMPASS_Ablation.Figures; %#ok<NASGU>

%% 4a. Regenerate ablation heatmaps from saved results only

% Run this section when only the figure style or layout changed. It does not
% recompute any threshold variant or modify the saved sensitivity results.
AblationPaths = make_COMPASS_analysis_paths();
if exist('COMPASS_Ablation','var') && ...
        isfield(COMPASS_Ablation,'Sensitivity')
    SavedSensitivity = COMPASS_Ablation.Sensitivity;
elseif exist('COMPASS_ThresholdSensitivityWithZ','var')
    SavedSensitivity = COMPASS_ThresholdSensitivityWithZ;
else
    sensitivityFile = fullfile( ...
        AblationPaths.Ablation,'COMPASS_threshold_sensitivity.mat');
    if ~isfile(sensitivityFile)
        error('Run Driver section 4 first. Missing: %s',sensitivityFile);
    end
    loadedSensitivity = load(sensitivityFile);
    if isfield(loadedSensitivity,'Sensitivity')
        SavedSensitivity = loadedSensitivity.Sensitivity;
    elseif isfield(loadedSensitivity,'COMPASS_ThresholdSensitivityWithZ')
        SavedSensitivity = ...
            loadedSensitivity.COMPASS_ThresholdSensitivityWithZ;
    else
        names = fieldnames(loadedSensitivity);
        if numel(names) ~= 1 || ...
                ~isstruct(loadedSensitivity.(names{1}))
            error('COMPASS:InvalidSavedSensitivity', ...
                'Could not identify sensitivity results in %s.', ...
                sensitivityFile);
        end
        SavedSensitivity = loadedSensitivity.(names{1});
    end
end

COMPASS_FigureStyle = make_COMPASS_figure_style();
TransitionFigureOptions = struct();
TransitionFigureOptions.Visible = "on";
TransitionFigureOptions.ExportResolution = ...
    COMPASS_FigureStyle.Export.PNGResolution;
TransitionFigureOptions.SaveDirectory = ...
    AblationPaths.AblationFigures;
COMPASS_ThresholdTransitionFigures = ...
    plot_COMPASS_threshold_transition_heatmaps( ...
    SavedSensitivity,TransitionFigureOptions);

%% 5. Run the three reported controlled perturbations

% This experiment is isolated from the source ICA files and saved COMPASS
% runs. Spatial core-energy redistribution and temporal additive outliers
% use five fixed-seed replicates; deterministic tissue redistribution uses
% one trajectory per component.
if ~exist('COMPASS','var') || numel(fieldnames(COMPASS)) ~= 6 || ...
        ~exist('Catalog','var')
    error('Run Driver section 1 first.');
end

PerturbationOptions = make_COMPASS_perturbation_config();
PerturbationOptions.RunKey = "GSP_ERBM";
PerturbationPaths = make_COMPASS_analysis_paths();
PerturbationOptions.Output.SaveDirectory = ...
    PerturbationPaths.Perturbation;
PerturbationOptions.Output.ForceOverwrite = true;

COMPASS_PerturbationResults = ...
    run_COMPASS_perturbation_validation( ...
    COMPASS,Catalog,PerturbationOptions);

%% 5a. Summarize and plot the perturbation trajectories

if ~exist('COMPASS_PerturbationResults','var')
    paths = make_COMPASS_analysis_paths();
    perturbationFile = fullfile(paths.Perturbation,"GSP_ERBM", ...
        "GSP_ERBM_COMPASS_perturbation_validation.mat");
    if ~isfile(perturbationFile)
        error('Run Driver section 5 first. Missing: %s',perturbationFile);
    end
    loadedPerturbation = load(perturbationFile,'PerturbationResults');
    COMPASS_PerturbationResults = loadedPerturbation.PerturbationResults;
end

COMPASS_PerturbationSummary = ...
    summarize_COMPASS_perturbation_validation( ...
    COMPASS_PerturbationResults);
disp(COMPASS_PerturbationSummary.SpatialDoseResponse);
disp(COMPASS_PerturbationSummary.TemporalDoseResponse);
disp(COMPASS_PerturbationSummary.TissueDoseResponse);

perturbationSummaryDirectory = fullfile( ...
    string(COMPASS_PerturbationResults.Options.Output.SaveDirectory), ...
    string(COMPASS_PerturbationResults.RunKey));
save(fullfile(perturbationSummaryDirectory, ...
    'COMPASS_perturbation_summary.mat'),'COMPASS_PerturbationSummary');
writetable(COMPASS_PerturbationSummary.TrajectoryTable,fullfile( ...
    perturbationSummaryDirectory,'perturbation_trajectory_summary.csv'));
writetable(COMPASS_PerturbationSummary.DoseResponseTable,fullfile( ...
    perturbationSummaryDirectory,'perturbation_dose_response.csv'));

