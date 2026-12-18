function Data = collect_COMPASS_domain_assignment_figure_data(COMPASS)
%COLLECT_COMPASS_DOMAIN_ASSIGNMENT_FIGURE_DATA Build expanded-set counts.
% Loads only the six canonical saved COMPASS results that are absent from
% the supplied structure. Domain assignments are reconstructed with the
% current reference configuration and do not modify the saved result files.

arguments
    COMPASS struct = struct()
end

catalog = make_COMPASS_dataset_catalog();
reference = make_COMPASS_reference_config();
expectedSchema = string(reference.SchemaVersion);
Results = struct();

warningState = warning('query','MATLAB:unknownElementsNowStruc');
warning('off','MATLAB:unknownElementsNowStruc');
warningCleanup = onCleanup(@() warning( ...
    warningState.state,'MATLAB:unknownElementsNowStruc'));

for k = 1:numel(catalog)
    cfg = catalog(k);
    key = matlab.lang.makeValidName(cfg.ResultsPrefix);
    resultFile = fullfile(cfg.out_dir, ...
        [cfg.ResultsPrefix '_COMPASS_results.mat']);
    if isfield(COMPASS,key)
        R = COMPASS.(key);
    else
        if ~isfile(resultFile)
            error('COMPASS:MissingDomainFigureSource', ...
                'Missing canonical result for %s: %s',key,resultFile);
        end
        loaded = load(resultFile,'R');
        if ~isfield(loaded,'R')
            error('COMPASS:InvalidDomainFigureSource', ...
                'Saved file does not contain R: %s',resultFile);
        end
        R = loaded.R;
    end
    schema = get_schema_version(R);
    if schema ~= expectedSchema
        error('COMPASS:OutdatedDomainFigureSource', ...
            '%s uses schema %s; expected %s.',key,schema,expectedSchema);
    end
    Results.(key) = R;
end

opts = struct();
opts.PrintReport = false;
opts.SaveDirectory = "";
opts.AssignmentOptions = reference.Domain;
[~, Characterization] = summarize_COMPASS_expanded_domain_set( ...
    Results,opts);

counts = Characterization.TierCounts;
summary = Characterization.RunSummary;

if any(counts.A + counts.B + counts.C + counts.D ~= ...
        counts.TotalMemberships)
    error('COMPASS:InvalidDomainFigureCounts', ...
        'Priority-class counts do not sum to total domain memberships.');
end
if height(summary) ~= numel(catalog)
    error('COMPASS:IncompleteDomainFigureSummary', ...
        'Expected one expanded-set summary for each of the six runs.');
end

Data = struct();
Data.SchemaVersion = expectedSchema;
Data.GeneratedAt = datetime('now','TimeZone','local');
Data.Mode = "expanded";
Data.DomainThreshold = reference.Domain.expandedMinDomainCoverage;
Data.DatasetOrder = ["GSP","HCP","BSNIP2"];
Data.AlgorithmOrder = ["ERBM","InfoMax"];
Data.PriorityLabels = ["A","B","C","D"];
Data.DomainOrder = unique(string(counts.Domain),'stable');
Data.Counts = counts;
Data.RunSummary = summary;
Data.Definitions = Characterization.Definitions;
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
