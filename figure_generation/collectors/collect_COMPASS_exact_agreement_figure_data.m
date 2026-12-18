function Data = collect_COMPASS_exact_agreement_figure_data(options)
%COLLECT_COMPASS_EXACT_AGREEMENT_FIGURE_DATA Pool canonical agreement counts.
% Reads the saved matched-characterization analysis. Exact-agreement rates
% are reconstructed by pooling pair-level numerators and denominators, not
% by averaging comparison-level percentages.

arguments
    options.AgreementFile (1,1) string = ""
end

paths = make_COMPASS_analysis_paths();
if strlength(options.AgreementFile) == 0
    options.AgreementFile = fullfile(paths.MatchedAgreement, ...
        "COMPASS_matched_characterization_agreement.mat");
end
if ~isfile(options.AgreementFile)
    error('COMPASS:MissingMatchedAgreement', ...
        'Saved matched-characterization result was not found: %s', ...
        options.AgreementFile);
end

loaded = load(options.AgreementFile,'Out');
if ~isfield(loaded,'Out') || ~isstruct(loaded.Out)
    error('COMPASS:InvalidMatchedAgreement', ...
        'Saved file does not contain the expected Out structure: %s', ...
        options.AgreementFile);
end
Out = loaded.Out;
requiredFields = {'Options','PairTable','Summary'};
if ~all(isfield(Out,requiredFields)) || ~istable(Out.PairTable) || ...
        ~istable(Out.Summary)
    error('COMPASS:InvalidMatchedAgreement', ...
        'Saved matched-characterization output is incomplete.');
end

validate_source_options(Out.Options);
Pair = Out.PairTable;
requiredColumns = { ...
    'Comparison','Relation','AcceptedForAgreement', ...
    'SamePriorityClass','ValidPriorityPair', ...
    'SameTissueTier','ValidTissueTierPair', ...
    'SameSpatialTier','ValidSpatialTierPair', ...
    'SameTemporalTier','ValidTemporalTierPair', ...
    'SameAnatomy','ValidAnatomyPair'};
if ~all(ismember(requiredColumns,Pair.Properties.VariableNames))
    missing = string(requiredColumns(~ismember( ...
        requiredColumns,Pair.Properties.VariableNames)));
    error('COMPASS:InvalidMatchedAgreementPairs', ...
        'Pair table lacks required columns: %s',strjoin(missing,', '));
end

relationValues = [ ...
    "within-dataset / across-algorithm"; ...
    "within-algorithm / across-dataset"];
scopeLabels = ["Within dataset";"Across datasets"];
comparisonCounts = [3;6];
measureKeys = ["PriorityClass";"TissueTier";"SpatialTier"; ...
    "TemporalTier";"BroadAnatomy"];
measureLabels = ["Priority class";"Tissue tier";"Spatial tier"; ...
    "Temporal tier";"Broad anatomy"];
sameColumns = ["SamePriorityClass";"SameTissueTier"; ...
    "SameSpatialTier";"SameTemporalTier";"SameAnatomy"];
validColumns = ["ValidPriorityPair";"ValidTissueTierPair"; ...
    "ValidSpatialTierPair";"ValidTemporalTierPair"; ...
    "ValidAnatomyPair"];

comparisonParts = cell(numel(relationValues),1);
for r = 1:numel(relationValues)
    relation = relationValues(r);
    scope = scopeLabels(r);
    relationRows = string(Pair.Relation) == relation;
    comparisons = unique(string(Pair.Comparison(relationRows)),'stable');
    if numel(comparisons) ~= comparisonCounts(r)
        error('COMPASS:UnexpectedAgreementComparisonCount', ...
            '%s has %d comparisons; expected %d.', ...
            relation,numel(comparisons),comparisonCounts(r));
    end
    perComparison = cell(numel(comparisons),1);
    for c = 1:numel(comparisons)
        comparison = comparisons(c);
        selected = relationRows & string(Pair.Comparison) == comparison;
        perComparison{c} = summarize_rows(Pair,selected,relation,scope, ...
            comparison,measureKeys,measureLabels,sameColumns,validColumns);
    end
    comparisonParts{r} = vertcat(perComparison{:});
end

PerComparison = vertcat(comparisonParts{:});
PerComparison = add_comparison_metadata( ...
    PerComparison,Out.ComparisonDefinitions);
validate_against_saved_summary(PerComparison,Out.Summary);

Data = struct();
Data.GeneratedAt = datetime('now','TimeZone','local');
Data.AgreementFile = options.AgreementFile;
Data.ComponentSet = string(Out.Options.ComponentSet);
Data.MaskMode = string(Out.Options.MaskMode);
Data.MatchThreshold = double(Out.Options.MatchThreshold);
Data.DomainMode = string(Out.Options.DomainMode);
Data.RelationOrder = relationValues;
Data.ScopeLabels = scopeLabels;
Data.ComparisonCounts = comparisonCounts;
Data.WithinDatasetOrder = ["GSP","BSNIP2","HCP"];
Data.AcrossDatasetPairOrder = [ ...
    "GSP-BSNIP2","GSP-HCP","BSNIP2-HCP"];
Data.AlgorithmOrder = ["ERBM","InfoMax"];
Data.MeasureOrder = measureKeys;
Data.MeasureLabels = measureLabels;
Data.PerComparison = PerComparison;
Data.PooledByCutoff = summarize_cutoff_groups(Pair, ...
    string(Pair.Relation) == relationValues(2), ...
    measureKeys,measureLabels,sameColumns,validColumns);
Data.SourceSummary = Out.Summary;
end

function T = summarize_rows(Pair,selected,relation,scope,comparison, ...
        measureKeys,measureLabels,sameColumns,validColumns)
accepted = selected & logical(Pair.AcceptedForAgreement);
nMeasures = numel(measureKeys);
[validN,sameN,rate] = count_agreement(Pair,accepted,sameColumns,validColumns);
T = table(repmat(relation,nMeasures,1),repmat(scope,nMeasures,1), ...
    repmat(comparison,nMeasures,1),measureKeys,measureLabels, ...
    repmat(sum(accepted),nMeasures,1),validN,sameN,rate,100*rate, ...
    'VariableNames',{'Relation','Scope','Comparison','Measure', ...
    'MeasureLabel','AcceptedPairs','ValidPairs','ExactAgreementCount', ...
    'ExactAgreementRate','ExactAgreementPercent'});
end

function T = summarize_cutoff_groups(Pair,across, ...
        measureKeys,measureLabels,sameColumns,validColumns)
% Pool assigned pairs across comparisons, retaining each outcome's valid N.
accepted = logical(Pair.AcceptedForAgreement);
selected = [across & accepted,across & ~accepted];
groups = ["Met cutoff","Below cutoff"];
nMeasures = numel(measureKeys);
parts = cell(numel(groups),1);
for g = 1:numel(groups)
    inGroup = selected(:,g);
    [validN,sameN,rate] = count_agreement(Pair,inGroup,sameColumns,validColumns);
    parts{g} = table(repmat(groups(g),nMeasures,1), ...
        repmat(sum(inGroup),nMeasures,1),measureKeys,measureLabels, ...
        validN,sameN,rate,100*rate, ...
        'VariableNames',{'CutoffGroup','AssignedPairs','Measure','MeasureLabel', ...
        'ValidPairs','ExactAgreementCount','ExactAgreementRate','ExactAgreementPercent'});
end
T = vertcat(parts{:});
end

function [validN,sameN,rate] = count_agreement(Pair,selected,sameColumns,validColumns)
nMeasures = numel(sameColumns);
validN = zeros(nMeasures,1);
sameN = zeros(nMeasures,1);
for m = 1:nMeasures
    valid = selected & logical(Pair.(validColumns(m)));
    validN(m) = sum(valid);
    sameN(m) = sum(valid & logical(Pair.(sameColumns(m))));
end
rate = sameN ./ validN;
end

function validate_source_options(options)
expected = { ...
    'ComponentSet',"all"; ...
    'MaskMode',"six-run-intersection"; ...
    'DomainMode',"expanded"};
for k = 1:size(expected,1)
    field = expected{k,1};
    value = expected{k,2};
    if ~isfield(options,field) || string(options.(field)) ~= value
        error('COMPASS:UnexpectedMatchedAgreementOptions', ...
            'Expected %s=%s in the saved agreement analysis.',field,value);
    end
end
if ~isfield(options,'MatchThreshold') || ...
        abs(double(options.MatchThreshold)-0.40) > 1e-12
    error('COMPASS:UnexpectedMatchedAgreementThreshold', ...
        'Expected the saved agreement threshold to be |r| >= 0.40.');
end
end

function T = add_comparison_metadata(T,definitions)
dataset = strings(height(T),1);
datasetPair = strings(height(T),1);
algorithm = strings(height(T),1);
comparisons = unique(string(T.Comparison),'stable');
for c = 1:numel(comparisons)
    comparison = comparisons(c);
    definition = definitions(string(definitions.Comparison)==comparison,:);
    if height(definition) ~= 1
        error('COMPASS:MissingAgreementComparisonDefinition', ...
            'Expected one definition for %s.',comparison);
    end
    [datasetA,algorithmA] = split_run_name(definition.RunA);
    [datasetB,algorithmB] = split_run_name(definition.RunB);
    take = string(T.Comparison)==comparison;
    if datasetA == datasetB
        dataset(take) = datasetA;
        datasetPair(take) = datasetA;
        algorithm(take) = algorithmA + "-" + algorithmB;
    elseif algorithmA == algorithmB
        dataset(take) = "Across datasets";
        datasetPair(take) = datasetA + "-" + datasetB;
        algorithm(take) = algorithmA;
    else
        error('COMPASS:UnexpectedAgreementComparison', ...
            'Unexpected comparison definition for %s.',comparison);
    end
end
T = addvars(T,dataset,datasetPair,algorithm,'After','Comparison', ...
    'NewVariableNames',{'Dataset','DatasetPair','Algorithm'});
end

function [dataset,algorithm] = split_run_name(runName)
parts = split(string(runName),"_");
if numel(parts) < 2
    error('COMPASS:InvalidAgreementRunName', ...
        'Could not parse run name %s.',string(runName));
end
algorithm = parts(end);
dataset = strjoin(parts(1:end-1),"_");
end

function validate_against_saved_summary(PerComparison,Summary)
mapping = { ...
    'PriorityClass','ValidPriorityPairs','SamePriorityClassCount'; ...
    'TissueTier','ValidTissueTierPairs','SameTissueTierCount'; ...
    'SpatialTier','ValidSpatialTierPairs','SameSpatialTierCount'; ...
    'TemporalTier','ValidTemporalTierPairs','SameTemporalTierCount'; ...
    'BroadAnatomy','ValidAnatomyPairs','SameAnatomyCount'};
comparisons = unique(string(PerComparison.Comparison),'stable');
for c = 1:numel(comparisons)
    comparison = comparisons(c);
    source = Summary(string(Summary.Comparison)==comparison,:);
    if height(source) ~= 1
        error('COMPASS:AgreementAggregationMismatch', ...
            'Saved summary lacks a unique row for %s.',comparison);
    end
    for m = 1:size(mapping,1)
        target = PerComparison(string(PerComparison.Comparison)==comparison & ...
            string(PerComparison.Measure)==string(mapping{m,1}),:);
        expectedValid = double(source.(mapping{m,2}));
        expectedSame = double(source.(mapping{m,3}));
        if height(target) ~= 1 || target.ValidPairs ~= expectedValid || ...
                target.ExactAgreementCount ~= expectedSame
            error('COMPASS:AgreementAggregationMismatch', ...
                'Agreement counts do not reproduce the saved summary.');
        end
    end
end
end
