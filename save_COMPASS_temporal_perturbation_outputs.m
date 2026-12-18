function Files = save_COMPASS_temporal_perturbation_outputs( ...
    baselineResult, componentID, replicate, TemporalStack, IndexTable, ...
    PerturbationState, options)
%SAVE_COMPASS_TEMPORAL_PERTURBATION_OUTPUTS Save exact time-course doses.
%
% Rows of TemporalStack are time points and columns are perturbation doses.
% The baseline is the column whose SpikeAmplitudeSD is zero.  Values are
% saved without re-standardization so the generated trajectory is exactly
% reproducible and can be plotted later in baseline-standard-deviation
% units without changing the data used by COMPASS.

runKey = string(baselineResult.ResultsPrefix);
perturbations = unique(string(IndexTable.Perturbation),'stable');
if numel(perturbations) ~= 1 || perturbations(1) ~= "TemporalAdditiveOutlier"
    error('COMPASS:InvalidTemporalOutputTable', ...
        ['Each temporal output table must contain exactly one ', ...
         'TemporalAdditiveOutlier trajectory.']);
end
if size(TemporalStack,2) ~= height(IndexTable)
    error('COMPASS:TemporalOutputSizeMismatch', ...
        ['TemporalStack has %d dose columns but IndexTable has %d ', ...
         'rows.'],size(TemporalStack,2),height(IndexTable));
end
if any(~isfinite(TemporalStack),'all')
    error('COMPASS:InvalidTemporalOutput', ...
        'TemporalStack contains nonfinite values.');
end

perturbation = perturbations(1);
perturbationToken = lower(string(sanitize_token(perturbation)));
componentDirectory = fullfile( ...
    string(options.SaveDirectory),runKey, ...
    sprintf('IC_%03d',componentID), ...
    sprintf('replicate_%02d',replicate), ...
    perturbationToken);
if ~isfolder(componentDirectory)
    mkdir(componentDirectory);
end
stem = sprintf('%s_IC%03d_rep%02d_%s', ...
    runKey,componentID,replicate,perturbationToken);

Files = struct();
Files.RunKey = runKey;
Files.IC = componentID;
Files.Replicate = replicate;
Files.Perturbation = perturbation;
Files.RawTrajectoryNifti = "";
Files.ZScoredTrajectoryNifti = "";
Files.TemporalTrajectoryMAT = "";
Files.TemporalTrajectoryCSV = "";
Files.IndexCSV = "";
Files.MetadataMAT = "";
Files.IndividualNiftis = strings(0,1);
Files.FullRunNiftis = strings(0,1);

baselineIndex = find(IndexTable.SpikeAmplitudeSD == 0);
if numel(baselineIndex) ~= 1
    error('COMPASS:TemporalBaselineDoseNotUnique', ...
        'Expected exactly one zero-amplitude temporal baseline.');
end
BaselineTemporalSD = std( ...
    TemporalStack(:,baselineIndex),0,'omitnan');
if ~isfinite(BaselineTemporalSD) || BaselineTemporalSD <= eps
    error('COMPASS:InvalidTemporalBaseline', ...
        'Saved temporal baseline has zero or invalid standard deviation.');
end

if options.SaveCSV
    indexFile = fullfile(componentDirectory,stem + "_index.csv");
    write_table_checked(IndexTable,indexFile,options.ForceOverwrite);
    Files.IndexCSV = indexFile;
end

if options.SaveCSV && options.SaveTemporalTrajectoryCSV
    variableNames = strings(1,size(TemporalStack,2));
    for k = 1:numel(variableNames)
        variableNames(k) = dose_variable_name( ...
            IndexTable.SpikeAmplitudeSD(k));
    end
    variableNames = matlab.lang.makeUniqueStrings(cellstr(variableNames));
    TrajectoryTable = array2table(TemporalStack, ...
        'VariableNames',variableNames);
    TrajectoryTable = addvars(TrajectoryTable, ...
        (1:size(TemporalStack,1))','Before',1, ...
        'NewVariableNames','TimePoint');
    trajectoryCSV = fullfile(componentDirectory, ...
        stem + "_timecourses.csv");
    write_table_checked(TrajectoryTable,trajectoryCSV, ...
        options.ForceOverwrite);
    Files.TemporalTrajectoryCSV = trajectoryCSV;
end

if options.SaveMAT && options.SaveTemporalTrajectoryMAT
    trajectoryMAT = fullfile(componentDirectory, ...
        stem + "_timecourses.mat");
    if isfile(trajectoryMAT) && ~options.ForceOverwrite
        error('COMPASS:OutputExists', ...
            'Refusing to overwrite existing trajectory: %s',trajectoryMAT);
    end
    save(trajectoryMAT,'TemporalStack','IndexTable', ...
        'PerturbationState','BaselineTemporalSD','options','-v7.3');
    Files.TemporalTrajectoryMAT = trajectoryMAT;
    Files.MetadataMAT = trajectoryMAT;
end
end

function write_table_checked(T,fileName,forceOverwrite)
if isfile(fileName) && ~forceOverwrite
    error('COMPASS:OutputExists', ...
        'Refusing to overwrite existing table: %s',fileName);
end
writetable(T,fileName);
end

function name = dose_variable_name(value)
token = strrep(sprintf('%.4g',double(value)),'.','p');
token = strrep(token,'-','m');
name = "Dose_" + token + "_SD";
end

function token = sanitize_token(value)
value = string(value);
if contains(value,':')
    value = extractBefore(value,':');
end
token = regexprep(char(value),'[^A-Za-z0-9]+','_');
end
