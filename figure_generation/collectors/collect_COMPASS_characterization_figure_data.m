function Data = collect_COMPASS_characterization_figure_data(COMPASS)
%COLLECT_COMPASS_CHARACTERIZATION_FIGURE_DATA Read and validate chart data.
% Counts are derived from the six current-schema ComponentPriorityTable
% objects. Missing in-memory runs are loaded from their canonical files.

arguments
    COMPASS struct = struct()
end

catalog = make_COMPASS_dataset_catalog();
expectedConfig = make_COMPASS_reference_config();
expectedSchema = string(expectedConfig.SchemaVersion);
Style = make_COMPASS_figure_style();

nRuns = numel(catalog);
priorityLabels = Style.Priority.Labels;
tierLabels = Style.Tier.Labels;
anatomySourceLabels = Style.Anatomy.SourceLabels;

priorityCounts = zeros(nRuns,numel(priorityLabels));
tissueCounts = zeros(nRuns,numel(tierLabels));
spatialCounts = zeros(nRuns,numel(tierLabels));
temporalCounts = zeros(nRuns,numel(tierLabels));
anatomyCounts = zeros(nRuns,numel(anatomySourceLabels));
nComponents = zeros(nRuns,1);
sourceFiles = strings(nRuns,1);
schemaVersions = strings(nRuns,1);

warningState = warning('query','MATLAB:unknownElementsNowStruc');
warning('off','MATLAB:unknownElementsNowStruc');
warningCleanup = onCleanup(@() warning( ...
    warningState.state,'MATLAB:unknownElementsNowStruc'));

for k = 1:nRuns
    cfg = catalog(k);
    key = matlab.lang.makeValidName(cfg.ResultsPrefix);
    sourceFile = fullfile(cfg.out_dir, ...
        [cfg.ResultsPrefix '_COMPASS_results.mat']);
    sourceFiles(k) = string(sourceFile);

    if isfield(COMPASS,key)
        R = COMPASS.(key);
    else
        if ~isfile(sourceFile)
            error('COMPASS:MissingFigureSource', ...
                'Missing canonical result for %s: %s',key,sourceFile);
        end
        loaded = load(sourceFile,'R');
        if ~isfield(loaded,'R')
            error('COMPASS:InvalidFigureSource', ...
                'Saved file does not contain R: %s',sourceFile);
        end
        R = loaded.R;
    end

    schemaVersions(k) = get_schema_version(R);
    if schemaVersions(k) ~= expectedSchema
        error('COMPASS:OutdatedFigureSource', ...
            ['%s uses schema %s, but figure generation requires %s. ' ...
             'Regenerate or reload the canonical COMPASS result first.'], ...
            key,schemaVersions(k),expectedSchema);
    end
    if ~isfield(R,'ComponentPriorityTable') || ...
            ~istable(R.ComponentPriorityTable)
        error('COMPASS:InvalidFigureSource', ...
            '%s does not contain a valid ComponentPriorityTable.',key);
    end

    T = R.ComponentPriorityTable;
    requiredVariables = ["PriorityClass","TissueTier","SpatialTier", ...
        "TemporalTier","DominantAnatomicalRegion"];
    missingVariables = setdiff(requiredVariables, ...
        string(T.Properties.VariableNames));
    if ~isempty(missingVariables)
        error('COMPASS:InvalidFigureSource', ...
            '%s is missing variables: %s',key, ...
            strjoin(missingVariables,', '));
    end

    if key == "GSP_ERBM"
        [found,rows] = ismember([42 56 27 70 87],T.IC);
        assert(all(found),'Missing priority-class examples from the GSP ERBM result.');
        representatives = T(rows, ...
            {'IC','PriorityClass','TissueTier','SpatialTier','TemporalTier'});
    end
    nComponents(k) = height(T);
    if nComponents(k) ~= cfg.ExpectedNComponents
        error('COMPASS:UnexpectedComponentCount', ...
            '%s contains %d components; expected %d.', ...
            key,nComponents(k),cfg.ExpectedNComponents);
    end

    priorityCodes = upper(extractBetween(string(T.PriorityClass),1,1));
    priorityCounts(k,:) = count_labels(priorityCodes,priorityLabels,key, ...
        "priority class");
    tissueCounts(k,:) = count_tiers(T.TissueTier,numel(tierLabels),key, ...
        "tissue");
    spatialCounts(k,:) = count_tiers(T.SpatialTier,numel(tierLabels),key, ...
        "spatial");
    temporalCounts(k,:) = count_tiers(T.TemporalTier,numel(tierLabels),key, ...
        "temporal");
    anatomyCounts(k,:) = count_labels( ...
        string(T.DominantAnatomicalRegion),anatomySourceLabels,key, ...
        "dominant anatomical region");

    countRows = [sum(priorityCounts(k,:)),sum(tissueCounts(k,:)), ...
        sum(spatialCounts(k,:)),sum(temporalCounts(k,:)), ...
        sum(anatomyCounts(k,:))];
    if any(countRows ~= nComponents(k))
        error('COMPASS:IncompleteFigureCounts', ...
            ['At least one characterization count for %s does not sum ' ...
             'to its %d components.'],key,nComponents(k));
    end
end

datasets = string({catalog.Dataset})';
algorithms = string({catalog.Algorithm})';
runKeys = string({catalog.ResultsPrefix})';
runLabels = replace(runKeys,"_"," ");

RunTable = table(datasets,algorithms,runKeys,nComponents, ...
    schemaVersions,sourceFiles,'VariableNames', ...
    {'Dataset','Algorithm','RunKey','NComponents','SchemaVersion', ...
     'SourceFile'});
PriorityTable = add_count_variables(RunTable,priorityCounts,priorityLabels);
TissueTierTable = add_count_variables(RunTable,tissueCounts, ...
    matlab.lang.makeValidName(tierLabels));
SpatialTierTable = add_count_variables(RunTable,spatialCounts, ...
    matlab.lang.makeValidName(tierLabels));
TemporalTierTable = add_count_variables(RunTable,temporalCounts, ...
    matlab.lang.makeValidName(tierLabels));
AnatomyTable = add_count_variables(RunTable,anatomyCounts, ...
    anatomySourceLabels);

Data = struct();
Data.SchemaVersion = expectedSchema;
Data.GeneratedAt = datetime('now','TimeZone','local');
Data.Catalog = catalog;
Data.RunTable = RunTable;
Data.RunKeys = runKeys;
Data.RunLabels = runLabels;
Data.PriorityLabels = priorityLabels;
Data.PriorityCounts = priorityCounts;
Data.PriorityTable = PriorityTable;
Data.TierLabels = tierLabels;
Data.TissueTierCounts = tissueCounts;
Data.SpatialTierCounts = spatialCounts;
Data.TemporalTierCounts = temporalCounts;
Data.Representatives = representatives;
Data.TissueTierTable = TissueTierTable;
Data.SpatialTierTable = SpatialTierTable;
Data.TemporalTierTable = TemporalTierTable;
Data.AnatomySourceLabels = anatomySourceLabels;
Data.AnatomyLabels = Style.Anatomy.Labels;
Data.AnatomyCounts = anatomyCounts;
Data.AnatomyTable = AnatomyTable;
end

function version = get_schema_version(R)
version = "missing schema";
if isfield(R,'COMPASSConfigSchemaVersion') && ...
        strlength(string(R.COMPASSConfigSchemaVersion)) > 0
    version = string(R.COMPASSConfigSchemaVersion);
elseif isfield(R,'COMPASSConfig') && isstruct(R.COMPASSConfig) && ...
        isfield(R.COMPASSConfig,'SchemaVersion')
    version = string(R.COMPASSConfig.SchemaVersion);
end
end

function counts = count_labels(values,allowed,key,description)
values = string(values);
unknown = setdiff(unique(values),allowed);
if any(ismissing(values))
    unknown = [unknown;"<missing>"];
end
if ~isempty(unknown)
    error('COMPASS:UnknownFigureCategory', ...
        '%s has unrecognized %s values: %s',key,description, ...
        strjoin(unique(unknown),', '));
end
counts = zeros(1,numel(allowed));
for j = 1:numel(allowed)
    counts(j) = sum(values == allowed(j));
end
end

function counts = count_tiers(values,nTiers,key,description)
values = double(values);
if any(~isfinite(values)) || any(values ~= round(values)) || ...
        any(values < 1) || any(values > nTiers)
    error('COMPASS:UnknownFigureTier', ...
        '%s has invalid %s-tier values.',key,description);
end
counts = zeros(1,nTiers);
for j = 1:nTiers
    counts(j) = sum(values == j);
end
end

function output = add_count_variables(base,counts,labels)
output = base;
variableNames = matlab.lang.makeUniqueStrings( ...
    matlab.lang.makeValidName(cellstr(labels)));
for j = 1:numel(variableNames)
    output.(variableNames{j}) = counts(:,j);
end
end
