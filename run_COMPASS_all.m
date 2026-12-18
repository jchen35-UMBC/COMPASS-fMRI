function [Results, Status, catalog] = run_COMPASS_all(opts)
%RUN_COMPASS_ALL Run or load all available primary COMPASS configurations.

if nargin < 1 || isempty(opts)
    opts = struct();
end
opts = set_default(opts, 'ForceOverwrite', false);
opts = set_default(opts, 'RecomputeOutdatedResults', false);
opts = set_default(opts, 'BackupOutdatedResults', true);
opts = set_default(opts, 'ContinueOnError', true);
opts = set_default(opts, 'SaveResult', true);
opts = set_default(opts, 'WriteStatusFile', true);
opts = set_default(opts, 'GenerateAlignmentOverlay', true);
opts = set_default(opts, 'COMPASSConfig', []);
opts = set_default(opts, 'Environment', make_COMPASS_environment());
analysisPaths = make_COMPASS_analysis_paths(opts.Environment.OutputRoot);
opts = set_default(opts, 'StatusFile',fullfile( ...
    analysisPaths.Root,'COMPASS_Run_Status.csv'));

catalog = make_COMPASS_dataset_catalog(opts.Environment);
expectedConfig = make_COMPASS_reference_config();
if ~isempty(opts.COMPASSConfig)
    expectedConfig = merge_COMPASS_config(expectedConfig,opts.COMPASSConfig);
end
validate_COMPASS_config(expectedConfig);
Results = struct();
rows = cell(numel(catalog), 9);

for k = 1:numel(catalog)
    cfg = catalog(k);
    key = matlab.lang.makeValidName(cfg.ResultsPrefix);
    resultFile = fullfile(cfg.out_dir, ...
        [cfg.ResultsPrefix '_COMPASS_results.mat']);

    rows{k, 1} = cfg.Dataset;
    rows{k, 2} = cfg.Algorithm;
    rows{k, 3} = string(cfg.ResultsPrefix);
    rows{k, 4} = cfg.RunStatus;
    rows{k, 5} = cfg.AllConfiguredInputsAvailable;
    rows{k, 6} = cfg.TimecourseAvailable;
    rows{k, 9} = string(resultFile);

    if cfg.RunStatus == "Pending"
        fprintf('Pending (intentionally skipped): %s - %s\n', ...
            cfg.ResultsPrefix, cfg.Notes);
        rows{k, 7} = "Pending";
        rows{k, 8} = cfg.Notes;
        continue;
    end

    if cfg.RunStatus ~= "Available"
        warning('COMPASS:RunSkipped', ...
            'Skipping %s because required inputs are unavailable. Expected temporal input: %s', ...
            cfg.ResultsPrefix,cfg.ic_temporal_file);
        rows{k, 7} = "Skipped";
        rows{k, 8} = "Missing required input";
        continue;
    end

    replaceOutdatedResult = false;
    if opts.SaveResult && isfile(resultFile) && ~opts.ForceOverwrite
        loaded = load(resultFile, 'R');
        if ~isfield(loaded, 'R')
            error('COMPASS:InvalidSavedResult', ...
                'Saved result does not contain R: %s', resultFile);
        end
        savedSchema = get_saved_schema_version(loaded.R);
        expectedSchema = string(expectedConfig.SchemaVersion);
        currentTemporalInput = isfield(loaded.R,'TemporalInputSHA256') && ...
            string(loaded.R.TemporalInputSHA256) == string(COMPASS_sha256_file(cfg.ic_temporal_file));
        if savedSchema == expectedSchema && currentTemporalInput
            loaded.R.ic_temporal_file = cfg.ic_temporal_file;
            Results.(key) = loaded.R;
            rows{k, 7} = "LoadedExisting";
            rows{k, 8} = "";
            fprintf('Loaded existing result: %s\n', resultFile);
            continue;
        elseif opts.RecomputeOutdatedResults
            replaceOutdatedResult = true;
            if opts.BackupOutdatedResults
                backupFile = make_outdated_backup_name( ...
                    resultFile,expectedSchema);
                if ~isfile(backupFile)
                    [copied,message] = copyfile(resultFile,backupFile);
                    if ~copied
                        error('COMPASS:ResultBackupFailed', ...
                            'Could not back up %s: %s',resultFile,message);
                    end
                    fprintf('Backed up outdated result: %s\n',backupFile);
                else
                    fprintf('Using existing outdated-result backup: %s\n', ...
                        backupFile);
                end
            end
            fprintf('Saved schema %s or temporal input differs; recomputing %s under %s.\n', ...
                savedSchema,cfg.ResultsPrefix,expectedSchema);
        else
            message = sprintf([ ...
                'Saved result for %s has a different schema or temporal input. ', ...
                'Set RecomputeOutdatedResults=true or ForceOverwrite=true.'], ...
                cfg.ResultsPrefix);
            rows{k, 7} = "OutdatedSchema";
            rows{k, 8} = string(message);
            if ~opts.ContinueOnError
                error('COMPASS:OutdatedSavedResult','%s',message);
            end
            warning('COMPASS:OutdatedSavedResult','%s',message);
            continue;
        end
    end

    cfg.ForceOverwrite = logical(opts.ForceOverwrite || replaceOutdatedResult);
    cfg.SaveResult = logical(opts.SaveResult);
    cfg.GenerateAlignmentOverlay = logical(opts.GenerateAlignmentOverlay);
    if ~isempty(opts.COMPASSConfig)
        cfg.COMPASSConfig = opts.COMPASSConfig;
    end
    try
        Results.(key) = run_COMPASS_dataset(cfg);
        rows{k, 7} = "Completed";
        rows{k, 8} = "";
    catch ME
        rows{k, 7} = "Failed";
        rows{k, 8} = string(ME.message);
        if ~opts.ContinueOnError
            rethrow(ME);
        end
        warning('COMPASS:RunFailed', '%s failed: %s', ...
            cfg.ResultsPrefix, ME.message);
    end
end

Status = cell2table(rows, 'VariableNames', { ...
    'Dataset', 'Algorithm', 'ResultsPrefix', 'ConfiguredStatus', ...
    'InputsAvailable', 'TemporalAvailable', 'ExecutionStatus', ...
    'Reason', 'ResultFile'});

if opts.WriteStatusFile
    statusDir = fileparts(opts.StatusFile);
    if ~isempty(statusDir) && ~isfolder(statusDir)
        mkdir(statusDir);
    end
    writetable(Status, opts.StatusFile);
    fprintf('Saved COMPASS run status: %s\n', opts.StatusFile);
end
end

function backupFile = make_outdated_backup_name(resultFile,expectedSchema)
[folder,name,extension] = fileparts(resultFile);
schemaToken = matlab.lang.makeValidName(char(expectedSchema));
backupFile = fullfile(folder, ...
    name + "_pre_" + string(schemaToken) + "_backup" + string(extension));
end

function version = get_saved_schema_version(R)
version = "missing schema";
if isfield(R,'COMPASSConfigSchemaVersion') && ...
        strlength(string(R.COMPASSConfigSchemaVersion)) > 0
    version = string(R.COMPASSConfigSchemaVersion);
elseif isfield(R,'COMPASSConfig') && isstruct(R.COMPASSConfig) && ...
        isfield(R.COMPASSConfig,'SchemaVersion')
    version = string(R.COMPASSConfig.SchemaVersion);
end
end

function opts = set_default(opts, fieldName, defaultValue)
if ~isfield(opts, fieldName) || isempty(opts.(fieldName))
    opts.(fieldName) = defaultValue;
end
end
