%% 1. Load the finalized COMPASS runs and practical-use configuration

clear; clc;

% Keep every relative lookup anchored to this driver, not to whatever
% directory MATLAB happened to use previously.
DriverDirectory = fileparts(mfilename('fullpath'));
if ~strcmpi(string(pwd),string(DriverDirectory))
    cd(DriverDirectory);
end

COMPASS_Environment = setup_COMPASS();
TemplateUtilityConfig = make_COMPASS_template_utility_config( ...
    COMPASS_Environment);

% SaveResult=true allows run_COMPASS_all to load the existing canonical MAT
% files.  With both overwrite and recomputation disabled, this phase cannot
% silently rebuild or replace a finalized COMPASS result.
loadOptions = struct();
loadOptions.ForceOverwrite = false;
loadOptions.RecomputeOutdatedResults = false;
loadOptions.BackupOutdatedResults = false;
loadOptions.ContinueOnError = false;
loadOptions.SaveResult = true;
loadOptions.WriteStatusFile = false;
loadOptions.GenerateAlignmentOverlay = false;
loadOptions.Environment = COMPASS_Environment;
[COMPASS,TemplateUtilityRunStatus,Catalog] = run_COMPASS_all(loadOptions);

if numel(fieldnames(COMPASS)) ~= 6
    error('COMPASS:IncompleteTemplateUtilityInputs', ...
        'Expected six finalized COMPASS runs; loaded %d.', ...
        numel(fieldnames(COMPASS)));
end
disp(TemplateUtilityRunStatus(:,{'ResultsPrefix','ExecutionStatus','ResultFile'}));

%% 2. Freeze the GSP ERBM template selection and construct all banks

% Run this section before section 3. The function uses only the
% GSP ERBM source characterization and NeuroMark metadata.  It does not
% inspect either blind BSNIP2 decomposition.
if ~exist('COMPASS','var') || ~exist('Catalog','var') || ...
        ~exist('TemplateUtilityConfig','var')
    error('Run section 1 first.');
end

COMPASS_TemplateFreeze = freeze_COMPASS_template_banks( ...
    COMPASS,Catalog,TemplateUtilityConfig);
disp(COMPASS_TemplateFreeze.BankTable);

%% 3. Construct the common evaluation mask

% The mask is the six-run functional-mask intersection restricted to
% NeuroMark's nonzero support. The same mask is later used for fidelity and
% blind-decomposition correspondence.
if ~exist('COMPASS_TemplateFreeze','var')
    analysisPaths = make_COMPASS_analysis_paths();
    freezeFile = fullfile(analysisPaths.TemplateUtility, ...
        'COMPASS_template_bank_freeze.mat');
    if ~isfile(freezeFile),error('Run section 2 first.');end
    loadedFreeze = load(freezeFile,'Frozen');
    COMPASS_TemplateFreeze = loadedFreeze.Frozen;
end
if ~exist('COMPASS','var') || ~exist('TemplateUtilityConfig','var')
    error('Run section 1 first.');
end

COMPASS_TemplateEvaluationMask = ...
    make_COMPASS_template_evaluation_mask( ...
    COMPASS,COMPASS_TemplateFreeze,TemplateUtilityConfig);

%% 4. Generate smoke-test and full 295-subject MOO-ICAR jobs

% This section writes GIFT batch files; it does not run constrained ICA on
% this Windows computer.  The subject images stored in the original GIFT
% parameter file live on the UMBC cluster.
if ~exist('COMPASS_TemplateFreeze','var') || ...
        ~exist('TemplateUtilityConfig','var')
    error('Run sections 1 and 2 first.');
end

COMPASS_MOOICARBatches = write_COMPASS_mooicar_batches( ...
    COMPASS_TemplateFreeze,TemplateUtilityConfig);
disp(COMPASS_MOOICARBatches.SmokeBatchTable);
disp(COMPASS_MOOICARBatches.BatchTable);
disp(COMPASS_MOOICARBatches.TransferManifest);

%% 5. Evaluate completed full MOO-ICAR outputs after cluster transfer

% Copy each complete cluster output directory into:
%   COMPASS_Final_Analysis/TemplateUtility/MOOICARResults/<Bank>
% The expected folders are COMPASS_Selected, COMPASS_NotRetained,
% and Neuromark.
if ~exist('COMPASS','var') || ~exist('TemplateUtilityConfig','var')
    error('Run section 1 first.');
end
if ~exist('COMPASS_TemplateFreeze','var')
    loadedFreeze=load(fullfile(TemplateUtilityConfig.OutputRoot, ...
        'COMPASS_template_bank_freeze.mat'),'Frozen');
    COMPASS_TemplateFreeze=loadedFreeze.Frozen;
end
if ~exist('COMPASS_TemplateEvaluationMask','var')
    loadedBlind=load(fullfile(TemplateUtilityConfig.BlindComparisonDirectory, ...
        'COMPASS_template_evaluation_mask.mat'),'Out');
    COMPASS_TemplateEvaluationMask=loadedBlind.Out;
end
if ~exist('COMPASS_MOOICARBatches','var')
    loadedBatch=load(fullfile(TemplateUtilityConfig.BatchDirectory, ...
        'COMPASS_mooicar_batch_specification.mat'),'Batch');
    COMPASS_MOOICARBatches=loadedBatch.Batch;
end

COMPASS_TemplateUtilityResults = evaluate_COMPASS_mooicar_outputs( ...
    COMPASS,COMPASS_TemplateFreeze,COMPASS_TemplateEvaluationMask, ...
    COMPASS_MOOICARBatches,TemplateUtilityConfig);
disp(COMPASS_TemplateUtilityResults.BankSummary);
