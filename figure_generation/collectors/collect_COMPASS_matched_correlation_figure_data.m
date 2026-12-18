function Data = collect_COMPASS_matched_correlation_figure_data(options)
%COLLECT_COMPASS_MATCHED_CORRELATION_FIGURE_DATA Read canonical matches.
% Uses the saved all-component Hungarian matches calculated in the six-run
% common mask. It never recomputes correlations, matching, or COMPASS.

arguments
    options.ReproducibilityFile (1,1) string = ""
end

paths = make_COMPASS_analysis_paths();
if strlength(options.ReproducibilityFile) == 0
    options.ReproducibilityFile = fullfile(paths.Reproducibility, ...
        "COMPASS_reproducibility_suite.mat");
end
if ~isfile(options.ReproducibilityFile)
    error('COMPASS:MissingReproducibilitySuite', ...
        'Saved reproducibility suite was not found: %s', ...
        options.ReproducibilityFile);
end

loaded = load(options.ReproducibilityFile,'Out');
if ~isfield(loaded,'Out') || ~isfield(loaded.Out,'Spatial')
    error('COMPASS:InvalidReproducibilitySuite', ...
        'Saved file does not contain Out.Spatial: %s', ...
        options.ReproducibilityFile);
end
Spatial = loaded.Out.Spatial;
required = {'PairSummary','Comparisons'};
if ~all(isfield(Spatial,required))
    error('COMPASS:InvalidSpatialReproducibility', ...
        'Out.Spatial lacks PairSummary or Comparisons.');
end

summary = Spatial.PairSummary;
keep = string(summary.ComponentSet) == "all" & ...
    string(summary.MaskMode) == "six-run-intersection" & ...
    ismember(string(summary.Relation),[ ...
    "within-dataset / across-algorithm", ...
    "within-algorithm / across-dataset"]);
summary = summary(keep,:);
if height(summary) ~= 9
    error('COMPASS:UnexpectedPrimaryComparisonCount', ...
        'Expected 9 primary comparisons; found %d.',height(summary));
end

assignmentParts = cell(height(summary),1);
scope = strings(height(summary),1);
displayLabel = strings(height(summary),1);
datasetPair = strings(height(summary),1);
algorithm = strings(height(summary),1);
comparisonKey = strings(height(summary),1);
threshold = NaN;

for k = 1:height(summary)
    runA = string(summary.RunA(k));
    runB = string(summary.RunB(k));
    [key,rep] = find_saved_comparison(Spatial.Comparisons,runA,runB);
    comparisonKey(k) = key;
    if string(rep.MatchingMethod) ~= "Hungarian"
        error('COMPASS:NonHungarianFigureSource', ...
            '%s uses %s matching.',key,string(rep.MatchingMethod));
    end
    currentThreshold = double(rep.Options.MatchThreshold);
    if isnan(threshold)
        threshold = currentThreshold;
    elseif abs(threshold-currentThreshold) > 1e-12
        error('COMPASS:InconsistentMatchThreshold', ...
            'Primary comparisons use inconsistent match thresholds.');
    end
    T = rep.MatchTable;
    requiredColumns = {'RunA','IC_A','RunB','IC_B', ...
        'SignedSpatialCorr','AbsSpatialCorr','AcceptedMatch'};
    if ~all(ismember(requiredColumns,T.Properties.VariableNames))
        error('COMPASS:InvalidMatchTable', ...
            '%s lacks required match-table columns.',key);
    end
    if height(T) ~= double(summary.AssignedPairs(k)) || height(T) ~= 100
        error('COMPASS:UnexpectedAssignedPairCount', ...
            '%s contains %d assignments; expected 100.',key,height(T));
    end
    if sum(logical(T.AcceptedMatch)) ~= double(summary.AcceptedPairs(k))
        error('COMPASS:AcceptedPairCountMismatch', ...
            'Accepted-pair count does not match the summary for %s.',key);
    end

    datasetA = string(summary.DatasetA(k));
    datasetB = string(summary.DatasetB(k));
    algorithmA = string(summary.AlgorithmA(k));
    algorithmB = string(summary.AlgorithmB(k));
    if datasetA == datasetB
        scope(k) = "within-dataset";
        displayLabel(k) = datasetA;
        datasetPair(k) = datasetA;
        algorithm(k) = algorithmA + "-" + algorithmB;
    elseif algorithmA == algorithmB
        scope(k) = "across-dataset";
        datasetPair(k) = datasetA + "-" + datasetB;
        displayLabel(k) = datasetPair(k);
        algorithm(k) = algorithmA;
    else
        error('COMPASS:UnexpectedPrimaryComparison', ...
            'Unexpected primary relation for %s versus %s.',runA,runB);
    end

    n = height(T);
    assignmentParts{k} = table( ...
        repmat(scope(k),n,1),repmat(displayLabel(k),n,1), ...
        repmat(datasetPair(k),n,1),repmat(algorithm(k),n,1), ...
        repmat(runA,n,1),double(T.IC_A),repmat(runB,n,1), ...
        double(T.IC_B),double(T.SignedSpatialCorr), ...
        double(T.AbsSpatialCorr),logical(T.AcceptedMatch), ...
        'VariableNames',{'Scope','DisplayLabel','DatasetPair', ...
        'Algorithm','RunA','IC_A','RunB','IC_B', ...
        'SignedSpatialCorr','AbsSpatialCorr','AcceptedMatch'});
end

summary = addvars(summary,scope,displayLabel,datasetPair,algorithm, ...
    comparisonKey,'Before',1,'NewVariableNames', ...
    {'Scope','DisplayLabel','DatasetPair','Algorithm','ComparisonKey'});

Data = struct();
Data.GeneratedAt = datetime('now','TimeZone','local');
Data.ReproducibilityFile = options.ReproducibilityFile;
Data.ComponentSet = "all";
Data.MaskMode = "six-run-intersection";
Data.MatchingMethod = "Hungarian";
Data.MatchThreshold = threshold;
Data.WithinDatasetOrder = ["GSP","BSNIP2","HCP"];
Data.AcrossDatasetPairOrder = [ ...
    "GSP-BSNIP2","GSP-HCP","BSNIP2-HCP"];
Data.AlgorithmOrder = ["ERBM","InfoMax"];
Data.Assignments = vertcat(assignmentParts{:});
Data.Summary = summary;
end

function [matchedKey,rep] = find_saved_comparison(comparisons,runA,runB)
keys = string(fieldnames(comparisons));
matchedKey = "";
rep = struct();
for q = 1:numel(keys)
    candidate = comparisons.(char(keys(q)));
    if string(candidate.RunA) == runA && string(candidate.RunB) == runB && ...
            string(candidate.MaskMode) == "six-run-intersection" && ...
            string(candidate.Options.ComponentSet) == "all"
        if strlength(matchedKey) > 0
            error('COMPASS:DuplicateSavedComparison', ...
                'Multiple saved comparisons match %s versus %s.',runA,runB);
        end
        matchedKey = keys(q);
        rep = candidate;
    end
end
if strlength(matchedKey) == 0
    error('COMPASS:MissingSavedComparison', ...
        'No saved six-run all-component comparison matches %s versus %s.', ...
        runA,runB);
end
end
