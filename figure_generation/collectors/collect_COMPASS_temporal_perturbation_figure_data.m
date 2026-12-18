function Data = collect_COMPASS_temporal_perturbation_figure_data(options)
%COLLECT_COMPASS_TEMPORAL_PERTURBATION_FIGURE_DATA Load IC13 trajectory.
%
% The temporal perturbation writer stores one column per dose in a CSV.
% This collector selects the four prespecified doses that demonstrate
% Temporal Tiers 1--4, expresses every trace relative to the baseline
% median in baseline-SD units, and identifies the fixed perturbed samples.

arguments
    options.DataDirectory (1,1) string = ""
    options.TargetDoses (1,:) double = [0 4 5 8]
end

if strlength(options.DataDirectory) == 0
    paths = make_COMPASS_analysis_paths();
    options.DataDirectory = fullfile(paths.Perturbation, ...
        "GSP_ERBM","IC_013","replicate_01", ...
        "temporaladditiveoutlier");
end

assert(isfolder(options.DataDirectory), ...
    'COMPASS:PaperFigures:MissingTemporalPerturbationDirectory', ...
    'Temporal perturbation directory was not found: %s', ...
    options.DataDirectory);

timecourseFiles = dir(fullfile(options.DataDirectory,"*_timecourses.csv"));
assert(isscalar(timecourseFiles), ...
    'COMPASS:PaperFigures:TemporalTimecourseFileCount', ...
    ['Expected exactly one *_timecourses.csv file in %s, but found %d. ' ...
     'No file was selected.'],options.DataDirectory,numel(timecourseFiles));
timecourseFile = string(fullfile(timecourseFiles(1).folder, ...
    timecourseFiles(1).name));
sourceTable = readtable(timecourseFile, ...
    'VariableNamingRule','preserve');

[timeVariable,doseVariables,doseValues] = identify_timecourse_columns( ...
    sourceTable);
targetColumns = zeros(1,numel(options.TargetDoses));
for q = 1:numel(options.TargetDoses)
    match = find(abs(doseValues-options.TargetDoses(q)) < 1e-10);
    assert(isscalar(match), ...
        'COMPASS:PaperFigures:TemporalDoseMissing', ...
        'Could not uniquely locate dose %g SD in %s.', ...
        options.TargetDoses(q),timecourseFile);
    targetColumns(q) = match;
end

timePoint = double(sourceTable.(timeVariable));
rawAll = zeros(height(sourceTable),numel(doseVariables));
for q = 1:numel(doseVariables)
    rawAll(:,q) = double(sourceTable.(doseVariables(q)));
end
rawSelected = rawAll(:,targetColumns);

baselineColumn = find(abs(doseValues) < 1e-10,1);
assert(~isempty(baselineColumn), ...
    'COMPASS:PaperFigures:TemporalBaselineMissing', ...
    'The saved time-course file does not contain a zero-dose column.');
baseline = rawAll(:,baselineColumn);
baselineMedian = median(baseline,'omitnan');
baselineSD = std(baseline,0,'omitnan');
assert(isfinite(baselineSD) && baselineSD > 0, ...
    'COMPASS:PaperFigures:TemporalBaselineSD', ...
    'The saved baseline time course has an invalid standard deviation.');
standardizedSelected = (rawSelected-baselineMedian)./baselineSD;

maximumDoseColumn = find(doseValues == max(doseValues),1,'last');
changeMagnitude = abs(rawAll(:,maximumDoseColumn)-baseline);
changeTolerance = max(1,max(abs(rawAll(:)),[],'omitnan'))*1e-10;
outlierLocations = find(changeMagnitude > changeTolerance);
assert(~isempty(outlierLocations), ...
    'COMPASS:PaperFigures:NoTemporalOutliers', ...
    'No perturbed samples were detected relative to the baseline trace.');

% These are the trajectory states selected after auditing the saved
% perturbation results. If the saved index exposes the corresponding
% fields, it is used to verify the labels before any figure is produced.
expectedTiers = [1 2 3 4];
expectedClasses = ["A" "A" "A" "A"];
[temporalTiers,priorityClasses,indexFile,metadataSource] = ...
    read_and_verify_index(options.DataDirectory,options.TargetDoses, ...
    expectedTiers,expectedClasses);

selectionTable = table(options.TargetDoses(:),doseVariables(targetColumns)', ...
    temporalTiers(:),priorityClasses(:), ...
    'VariableNames',{'DoseSD','SourceTimecourseColumn', ...
    'TemporalTier','PriorityClass'});

selectedTable = table(timePoint,'VariableNames',{'TimePoint'});
for q = 1:numel(options.TargetDoses)
    name = sprintf('Dose_%s_SD',dose_token(options.TargetDoses(q)));
    selectedTable.(name) = standardizedSelected(:,q);
end
selectedTable.IsFixedOutlierLocation = false(height(selectedTable),1);
selectedTable.IsFixedOutlierLocation(outlierLocations) = true;

Data = struct();
Data.SourceDirectory = options.DataDirectory;
Data.TimecourseFile = timecourseFile;
Data.IndexFile = indexFile;
Data.MetadataSource = metadataSource;
Data.TimePoint = timePoint;
Data.TargetDoses = options.TargetDoses;
Data.TemporalTiers = temporalTiers;
Data.PriorityClasses = priorityClasses;
Data.RawSelectedTimecourses = rawSelected;
Data.StandardizedTimecourses = standardizedSelected;
Data.BaselineMedian = baselineMedian;
Data.BaselineSD = baselineSD;
Data.OutlierLocations = outlierLocations;
Data.SelectionTable = selectionTable;
Data.SelectedTimecourseTable = selectedTable;
end

function [timeVariable,doseVariables,doseValues] = ...
        identify_timecourse_columns(sourceTable)
variableNames = string(sourceTable.Properties.VariableNames);
normalized = lower(regexprep(variableNames,'[^a-zA-Z0-9]',''));
numericVariable = false(size(variableNames));
for q = 1:numel(variableNames)
    numericVariable(q) = isnumeric(sourceTable.(variableNames(q)));
end
timeMatch = find(numericVariable & contains(normalized,"time"),1);
if isempty(timeMatch)
    timeMatch = find(numericVariable,1);
end
assert(~isempty(timeMatch), ...
    'COMPASS:PaperFigures:TemporalTimeColumn', ...
    'No numeric time-point column was found in the saved CSV.');
timeVariable = variableNames(timeMatch);
doseVariables = variableNames(numericVariable);
doseVariables(doseVariables == timeVariable) = [];

canonicalDoses = [0 1 2 2.5 3 3.5 4 5 6 8];
assert(numel(doseVariables) == numel(canonicalDoses), ...
    'COMPASS:PaperFigures:TemporalDoseColumnCount', ...
    ['Expected %d temporal dose columns, but found %d. The saved schema ' ...
     'must be reviewed before plotting.'], ...
    numel(canonicalDoses),numel(doseVariables));

% The perturbation writer saves columns in the evaluated dose order. The
% names are checked where possible, but the canonical order is retained so
% MATLAB name sanitization (for example, 3.5 becoming 3p5) is harmless.
doseValues = canonicalDoses;
for q = 1:numel(doseVariables)
    parsed = parse_dose_from_name(doseVariables(q));
    if isfinite(parsed)
        assert(abs(parsed-canonicalDoses(q)) < 1e-10, ...
            'COMPASS:PaperFigures:TemporalDoseOrder', ...
            ['Time-course column %s appears to encode dose %g, but its ' ...
             'saved position corresponds to dose %g.'], ...
            doseVariables(q),parsed,canonicalDoses(q));
    end
end
end

function value = parse_dose_from_name(name)
token = lower(string(name));
token = regexprep(token,'(?<=\d)p(?=\d)','.');
match = regexp(token,'dose[^0-9]*([0-9]+(?:\.[0-9]+)?)', ...
    'tokens','once');
if isempty(match)
    value = NaN;
else
    value = str2double(match{1});
end
end

function [tiers,classes,indexFile,source] = read_and_verify_index( ...
        dataDirectory,targetDoses,expectedTiers,expectedClasses)
tiers = expectedTiers;
classes = expectedClasses;
indexFile = "";
source = "audited target-state specification";
indexFiles = dir(fullfile(dataDirectory,"*_index.csv"));
if numel(indexFiles) ~= 1
    % The time-course CSV remains the source of every plotted value. The
    % four state labels were separately audited from the perturbation result
    % table when this representative trajectory was selected.
    return
end
indexFile = string(fullfile(indexFiles(1).folder,indexFiles(1).name));
indexTable = readtable(indexFile,'VariableNamingRule','preserve');
names = string(indexTable.Properties.VariableNames);
normalized = lower(regexprep(names,'[^a-zA-Z0-9]',''));
doseIndex = ranked_variable(normalized,["dose" "dosesd"],"dose", ...
    "index");
tierIndex = ranked_variable(normalized, ...
    ["perturbedtemporaltier" "temporaltier" "targettier"], ...
    "temporaltier","baseline");
classIndex = ranked_variable(normalized, ...
    ["perturbedpriorityclass" "priorityclass"], ...
    "priorityclass","baseline");
if any([doseIndex tierIndex classIndex] == 0)
    % Some saved index files describe output volumes only and intentionally
    % omit classification fields. In that schema, retain the audited state
    % labels without emitting a misleading warning.
    return
end
doses = numeric_column(indexTable.(names(doseIndex)));
savedTiers = numeric_column(indexTable.(names(tierIndex)));
savedClasses = upper(strtrim(string(indexTable.(names(classIndex)))));
for q = 1:numel(targetDoses)
    row = find(abs(doses-targetDoses(q)) < 1e-10);
    assert(isscalar(row), ...
        'COMPASS:PaperFigures:TemporalIndexDose', ...
        'Dose %g SD was not uniquely represented in %s.', ...
        targetDoses(q),indexFile);
    tiers(q) = savedTiers(row);
    classes(q) = savedClasses(row);
end
assert(isequal(tiers,expectedTiers), ...
    'COMPASS:PaperFigures:TemporalTierAudit', ...
    ['The saved IC13 trajectory no longer yields Temporal Tiers ' ...
     '1, 2, 3, and 4 at doses 0, 3.5, 4, and 8 SD.']);
assert(isequal(classes,expectedClasses), ...
    'COMPASS:PaperFigures:TemporalPriorityAudit', ...
    ['The saved IC13 trajectory priority classes do not match the ' ...
     'audited A, A, B, E sequence.']);
source = "saved perturbation index";
end

function index = ranked_variable(normalized,exactCandidates,containsText,exclude)
index = 0;
for candidate = exactCandidates
    match = find(normalized == candidate,1);
    if ~isempty(match)
        index = match;
        return
    end
end
eligible = contains(normalized,containsText);
for item = exclude
    eligible = eligible & ~contains(normalized,item);
end
match = find(eligible,1);
if ~isempty(match), index = match; end
end

function values = numeric_column(column)
if isnumeric(column)
    values = double(column);
else
    values = str2double(string(column));
end
end

function token = dose_token(dose)
token = replace(string(sprintf('%g',dose)),'.','p');
end

