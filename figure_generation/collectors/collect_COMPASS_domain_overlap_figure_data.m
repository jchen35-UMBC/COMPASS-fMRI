function Data = collect_COMPASS_domain_overlap_figure_data(options)
%COLLECT_COMPASS_DOMAIN_OVERLAP_FIGURE_DATA Read contextual-domain overlap.
% Uses the saved expanded-domain matched-characterization analysis. It does
% not rerun matching, domain assignment, or COMPASS characterization.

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
if ~isfield(loaded,'Out') || ~isstruct(loaded.Out) || ...
        ~isfield(loaded.Out,'Options') || ...
        ~isfield(loaded.Out,'Summary') || ...
        ~istable(loaded.Out.Summary)
    error('COMPASS:InvalidMatchedAgreement', ...
        'Saved matched-characterization output is incomplete.');
end
Out = loaded.Out;
validate_source_options(Out.Options);

S = Out.Summary;
required = {'Comparison','RunA','RunB','Relation','AcceptedPairs', ...
    'BothDomainAssignedCount','BothDomainAssignedRate', ...
    'SharedDomainCount','SharedDomainGivenBothAssignedRate'};
if ~all(ismember(required,S.Properties.VariableNames))
    missing = string(required(~ismember(required,S.Properties.VariableNames)));
    error('COMPASS:InvalidDomainOverlapSummary', ...
        'Agreement summary lacks required columns: %s',strjoin(missing,', '));
end
if height(S) ~= 9
    error('COMPASS:UnexpectedDomainOverlapComparisonCount', ...
        'Expected nine primary comparisons; found %d.',height(S));
end

n = height(S);
scope = strings(n,1);
dataset = strings(n,1);
datasetPair = strings(n,1);
algorithm = strings(n,1);
for k = 1:n
    [datasetA,algorithmA] = split_run_name(S.RunA(k));
    [datasetB,algorithmB] = split_run_name(S.RunB(k));
    if datasetA == datasetB && algorithmA ~= algorithmB
        scope(k) = "Within dataset";
        dataset(k) = datasetA;
        datasetPair(k) = datasetA;
        algorithm(k) = algorithmA + "-" + algorithmB;
    elseif datasetA ~= datasetB && algorithmA == algorithmB
        scope(k) = "Across datasets";
        dataset(k) = "Across datasets";
        datasetPair(k) = datasetA + "-" + datasetB;
        algorithm(k) = algorithmA;
    else
        error('COMPASS:UnexpectedDomainOverlapComparison', ...
            'Unexpected comparison %s.',string(S.Comparison(k)));
    end
end

accepted = double(S.AcceptedPairs);
bothCount = double(S.BothDomainAssignedCount);
sharedCount = double(S.SharedDomainCount);
bothRate = double(S.BothDomainAssignedRate);
sharedGivenBothRate = double(S.SharedDomainGivenBothAssignedRate);
if any(sharedCount > bothCount | bothCount > accepted)
    error('COMPASS:InvalidDomainOverlapCounts', ...
        'Expected Shared <= BothAssigned <= Accepted for every comparison.');
end
assert_rates(accepted,bothCount,bothRate, ...
    'BothDomainAssignedRate');
assert_rates(bothCount,sharedCount,sharedGivenBothRate, ...
    'SharedDomainGivenBothAssignedRate');

Comparisons = table(scope,string(S.Relation),string(S.Comparison), ...
    string(S.RunA),string(S.RunB),dataset,datasetPair,algorithm, ...
    accepted,bothCount,100*bothRate,sharedCount,100*sharedGivenBothRate, ...
    'VariableNames',{'Scope','Relation','Comparison','RunA','RunB', ...
    'Dataset','DatasetPair','Algorithm','AcceptedPairs', ...
    'BothDomainAssignedCount','BothDomainAssignedPercent', ...
    'SharedDomainCount','SharedGivenBothAssignedPercent'});

Data = struct();
Data.GeneratedAt = datetime('now','TimeZone','local');
Data.AgreementFile = options.AgreementFile;
Data.ComponentSet = string(Out.Options.ComponentSet);
Data.MaskMode = string(Out.Options.MaskMode);
Data.MatchThreshold = double(Out.Options.MatchThreshold);
Data.DomainMode = string(Out.Options.DomainMode);
Data.WithinDatasetOrder = ["GSP","BSNIP2","HCP"];
Data.AcrossDatasetPairOrder = [ ...
    "GSP-BSNIP2","GSP-HCP","BSNIP2-HCP"];
Data.AlgorithmOrder = ["ERBM","InfoMax"];
Data.Comparisons = Comparisons;
Data.SourceSummary = S;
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

function [dataset,algorithm] = split_run_name(runName)
parts = split(string(runName),"_");
if numel(parts) < 2
    error('COMPASS:InvalidAgreementRunName', ...
        'Could not parse run name %s.',string(runName));
end
algorithm = parts(end);
dataset = strjoin(parts(1:end-1),"_");
end

function assert_rates(denominator,numerator,reported,name)
calculated = nan(size(denominator));
valid = denominator > 0;
calculated(valid) = numerator(valid)./denominator(valid);
if any(abs(calculated(valid)-reported(valid)) > 1e-12) || ...
        any(~isnan(reported(~valid)))
    error('COMPASS:DomainOverlapRateMismatch', ...
        '%s does not reproduce its saved counts.',name);
end
end
