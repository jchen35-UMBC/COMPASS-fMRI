function Out = run_COMPASS_matched_characterization_agreement( ...
    COMPASS,Reproducibility,opts)
%RUN_COMPASS_MATCHED_CHARACTERIZATION_AGREEMENT
% Diagnostic agreement analysis for spatially matched COMPASS components.
%
% This function does not change component scores, tiers, classes, domain
% assignments, masks, or Hungarian matches. It reads the all-component
% matches produced by run_COMPASS_cross_run_reproducibility and asks whether
% accepted spatial pairs receive the same COMPASS characterization.

arguments
    COMPASS struct
    Reproducibility struct
    opts (1,1) struct = struct
end

opts = option_defaults(opts,struct( ...
    'ComponentSet',"all", ...
    'MaskMode',"six-run-intersection", ...
    'MatchThreshold',0.40, ...
    'PrintReport',true, ...
    'SaveDirectory',""));
opts.ComponentSet = string(opts.ComponentSet);
opts.MaskMode = string(opts.MaskMode);
opts.DomainMode = "expanded";
opts.SaveDirectory = string(opts.SaveDirectory);

if ~isscalar(opts.ComponentSet) || opts.ComponentSet ~= "all"
    error('COMPASS:InvalidAgreementComponentSet', ...
        'Matched characterization agreement currently requires ComponentSet="all".');
end
if ~isscalar(opts.MaskMode) || opts.MaskMode ~= "six-run-intersection"
    error('COMPASS:InvalidAgreementMaskMode', ...
        'Matched characterization agreement requires the six-run mask.');
end
if ~isscalar(opts.MatchThreshold) || ~isfinite(opts.MatchThreshold) || ...
        opts.MatchThreshold < 0 || opts.MatchThreshold > 1
    error('COMPASS:InvalidAgreementThreshold', ...
        'MatchThreshold must be a finite scalar from 0 to 1.');
end
if ~isfield(Reproducibility,'Comparisons') || ...
        ~isstruct(Reproducibility.Comparisons)
    error('COMPASS:MissingReproducibilityComparisons', ...
        ['Reproducibility.Comparisons is missing. Run Driver section 1c ' ...
         'before this diagnostic.']);
end

ComparisonDefinitions = table( ...
    ["GSP_ERBM";"BSNIP2_ERBM";"HCP_ERBM"; ...
     "GSP_ERBM";"GSP_ERBM";"BSNIP2_ERBM"; ...
     "GSP_InfoMax";"GSP_InfoMax";"BSNIP2_InfoMax"], ...
    ["GSP_InfoMax";"BSNIP2_InfoMax";"HCP_InfoMax"; ...
     "BSNIP2_ERBM";"HCP_ERBM";"HCP_ERBM"; ...
     "BSNIP2_InfoMax";"HCP_InfoMax";"HCP_InfoMax"], ...
    [repmat("within-dataset / across-algorithm",3,1); ...
     repmat("within-algorithm / across-dataset",6,1)], ...
    'VariableNames',{'RunA','RunB','Relation'});
ComparisonDefinitions.Comparison = ...
    ComparisonDefinitions.RunA + "__vs__" + ComparisonDefinitions.RunB;

requiredRuns = unique([ComparisonDefinitions.RunA;ComparisonDefinitions.RunB]);
missingRuns = requiredRuns(~isfield(COMPASS,cellstr(requiredRuns)));
if ~isempty(missingRuns)
    error('COMPASS:MissingAgreementRuns','Missing runs: %s', ...
        strjoin(missingRuns,', '));
end

AnatomyCategories = ["Cortex","SubcorticalGray","Brainstem", ...
    "Cerebellum","Ventricle","WhiteMatter"];

nComparisons = height(ComparisonDefinitions);
summaryParts = cell(nComparisons,1);
pairParts = cell(nComparisons,1);
DomainOrder = strings(0,1);

for p = 1:nComparisons
    runA = ComparisonDefinitions.RunA(p);
    runB = ComparisonDefinitions.RunB(p);
    comparison = ComparisonDefinitions.Comparison(p);
    relation = ComparisonDefinitions.Relation(p);

    Rep = find_comparison(Reproducibility.Comparisons,runA,runB, ...
        opts.ComponentSet,opts.MaskMode);
    Pair = build_pair_table(Rep.MatchTable,comparison,relation, ...
        opts.MatchThreshold,AnatomyCategories);

    [memberA,domainsA] = get_domain_membership( ...
        COMPASS.(runA),Pair.IC_A,opts.DomainMode);
    [memberB,domainsB] = get_domain_membership( ...
        COMPASS.(runB),Pair.IC_B,opts.DomainMode);
    if ~isequal(domainsA,domainsB)
        error('COMPASS:DomainOrderMismatch', ...
            '%s and %s have different functional-domain orders.',runA,runB);
    end
    if isempty(DomainOrder)
        DomainOrder = domainsA;
    elseif ~isequal(DomainOrder,domainsA)
        error('COMPASS:DomainOrderMismatch', ...
            'Functional-domain order is inconsistent across comparisons.');
    end

    Pair.DomainCount_A = sum(memberA,2);
    Pair.DomainCount_B = sum(memberB,2);
    Pair.BothDomainAssigned = any(memberA,2)&any(memberB,2);
    Pair.AnySharedDomain = Pair.BothDomainAssigned&any(memberA&memberB,2);
    Pair.DomainSet_A = membership_labels(memberA,DomainOrder);
    Pair.DomainSet_B = membership_labels(memberB,DomainOrder);

    summaryParts{p} = summarize_pair(Pair,runA,runB,comparison,relation, ...
        opts.MatchThreshold,opts.DomainMode);
    pairParts{p} = Pair;
end

Summary = vertcat(summaryParts{:});
PairTable = vertcat(pairParts{:});

Out = struct();
Out.Options = opts;
Out.ComparisonDefinitions = ComparisonDefinitions;
Out.AnatomyCategories = AnatomyCategories;
Out.DomainOrder = DomainOrder;
Out.Summary = Summary;
Out.PairTable = PairTable;

if opts.PrintReport
    print_report(Out);
end

if strlength(opts.SaveDirectory)>0
    if ~isfolder(opts.SaveDirectory), mkdir(opts.SaveDirectory); end
    save(fullfile(opts.SaveDirectory, ...
        'COMPASS_matched_characterization_agreement.mat'),'Out','-v7.3');
    writetable(Summary,fullfile(opts.SaveDirectory, ...
        'COMPASS_matched_characterization_agreement_summary.csv'));
    writetable(PairTable,fullfile(opts.SaveDirectory, ...
        'COMPASS_matched_characterization_agreement_pairs.csv'));
end
end

function Rep = find_comparison(comparisons,runA,runB,componentSet,maskMode)
fields = fieldnames(comparisons);
for k = 1:numel(fields)
    candidate = comparisons.(fields{k});
    if string(candidate.RunA)==runA && string(candidate.RunB)==runB && ...
            string(candidate.Options.ComponentSet)==componentSet && ...
            string(candidate.MaskMode)==maskMode
        Rep = candidate;
        return
    end
end
error('COMPASS:AgreementComparisonNotFound', ...
    ['No %s, %s comparison was found for %s versus %s. Run Driver ' ...
     'section 1c with all components and the requested mask mode.'], ...
    componentSet,maskMode,runA,runB);
end

function Pair = build_pair_table(T,comparison,relation,threshold,anatomyCategories)
required = ["RunA","IC_A","RunB","IC_B","SignedSpatialCorr", ...
    "AbsSpatialCorr","PriorityClass_A","PriorityClass_B", ...
    "TissueTier_A","TissueTier_B","SpatialTier_A","SpatialTier_B", ...
    "TemporalTier_A","TemporalTier_B","Anatomy_A","Anatomy_B"];
missing = required(~ismember(required,string(T.Properties.VariableNames)));
if ~isempty(missing)
    error('COMPASS:MissingAgreementColumns', ...
        'MatchTable lacks columns: %s',strjoin(missing,', '));
end

n = height(T);
Pair = table(repmat(comparison,n,1),repmat(relation,n,1), ...
    string(T.RunA),double(T.IC_A),string(T.RunB),double(T.IC_B), ...
    double(T.SignedSpatialCorr),double(T.AbsSpatialCorr), ...
    double(T.AbsSpatialCorr)>=threshold, ...
    'VariableNames',{'Comparison','Relation','RunA','IC_A','RunB','IC_B', ...
    'SignedSpatialCorr','AbsSpatialCorr','AcceptedForAgreement'});

Pair.PriorityClass_A = priority_letter(T.PriorityClass_A);
Pair.PriorityClass_B = priority_letter(T.PriorityClass_B);
Pair.ValidPriorityPair = Pair.PriorityClass_A~=""&Pair.PriorityClass_B~="";
Pair.SamePriorityClass = Pair.ValidPriorityPair& ...
    Pair.PriorityClass_A==Pair.PriorityClass_B;

for stem = ["TissueTier","SpatialTier","TemporalTier"]
    a = double(T.(stem+"_A"));
    b = double(T.(stem+"_B"));
    valid = isfinite(a)&isfinite(b);
    Pair.(stem+"_A") = a;
    Pair.(stem+"_B") = b;
    Pair.("Valid"+stem+"Pair") = valid;
    Pair.("Same"+stem) = valid&a==b;
end

Pair.Anatomy_A = strtrim(string(T.Anatomy_A));
Pair.Anatomy_B = strtrim(string(T.Anatomy_B));
Pair.ValidAnatomyPair = ismember(Pair.Anatomy_A,anatomyCategories)& ...
    ismember(Pair.Anatomy_B,anatomyCategories);
Pair.SameAnatomy = Pair.ValidAnatomyPair&Pair.Anatomy_A==Pair.Anatomy_B;
end

function [member,domainOrder] = get_domain_membership(R,componentIDs,~)
if ~isfield(R,'FunctionalDomainAssignment') || ...
        ~isstruct(R.FunctionalDomainAssignment)
    error('COMPASS:MissingDomainAssignment', ...
        ['%s lacks FunctionalDomainAssignment. Run Driver section 1b ' ...
         'before this diagnostic.'],result_name(R));
end
A = R.FunctionalDomainAssignment;
required = {'WideTable','DomainOrder'};
if ~all(isfield(A,required)) || ~istable(A.WideTable) || ...
        ~ismember('IC',A.WideTable.Properties.VariableNames)
    error('COMPASS:InvalidDomainAssignment', ...
        '%s has an incomplete FunctionalDomainAssignment.',result_name(R));
end
field = 'IncludedMatrix';
if ~isfield(A,field)
    error('COMPASS:MissingDomainMembershipMatrix', ...
        '%s lacks %s.',result_name(R),field);
end

matrix = logical(A.(field));
domainOrder = string(A.DomainOrder(:))';
if size(matrix,1)~=height(A.WideTable) || ...
        size(matrix,2)~=numel(domainOrder)
    error('COMPASS:InvalidDomainMembershipMatrix', ...
        '%s has a membership-matrix size mismatch.',result_name(R));
end
[found,row] = ismember(double(componentIDs),double(A.WideTable.IC));
if ~all(found)
    error('COMPASS:MissingDomainComponent', ...
        '%s domain assignment lacks IC(s): %s',result_name(R), ...
        strjoin(string(componentIDs(~found)),', '));
end
member = matrix(row,:);
end

function labels = membership_labels(member,domainOrder)
labels = strings(size(member,1),1);
for k = 1:size(member,1)
    labels(k) = strjoin(domainOrder(member(k,:)),"|");
end
end

function S = summarize_pair(Pair,runA,runB,comparison,relation,threshold,domainMode)
accepted = logical(Pair.AcceptedForAgreement);
nAccepted = sum(accepted);

[priorityRate,priorityN,priorityCount] = agreement_rate( ...
    Pair.SamePriorityClass,accepted&Pair.ValidPriorityPair);
[tissueRate,tissueN,tissueCount] = agreement_rate( ...
    Pair.SameTissueTier,accepted&Pair.ValidTissueTierPair);
[spatialRate,spatialN,spatialCount] = agreement_rate( ...
    Pair.SameSpatialTier,accepted&Pair.ValidSpatialTierPair);
[temporalRate,temporalN,temporalCount] = agreement_rate( ...
    Pair.SameTemporalTier,accepted&Pair.ValidTemporalTierPair);
[anatomyRate,anatomyN,anatomyCount] = agreement_rate( ...
    Pair.SameAnatomy,accepted&Pair.ValidAnatomyPair);

bothDomain = accepted&Pair.BothDomainAssigned;
sharedDomain = accepted&Pair.AnySharedDomain;

S = table(comparison,runA,runB,relation,string(domainMode),threshold, ...
    height(Pair),nAccepted,safe_median(Pair.AbsSpatialCorr(accepted)), ...
    priorityN,priorityCount,priorityRate, ...
    tissueN,tissueCount,tissueRate,spatialN,spatialCount,spatialRate, ...
    temporalN,temporalCount,temporalRate,anatomyN,anatomyCount,anatomyRate, ...
    sum(bothDomain),safe_ratio(sum(bothDomain),nAccepted), ...
    sum(sharedDomain),safe_ratio(sum(sharedDomain),nAccepted), ...
    safe_ratio(sum(sharedDomain),sum(bothDomain)), ...
    'VariableNames',{'Comparison','RunA','RunB','Relation','DomainMode', ...
    'MatchThreshold','AssignedPairs','AcceptedPairs','MedianAcceptedAbsCorr', ...
    'ValidPriorityPairs','SamePriorityClassCount','SamePriorityClassRate', ...
    'ValidTissueTierPairs','SameTissueTierCount','SameTissueTierRate', ...
    'ValidSpatialTierPairs','SameSpatialTierCount','SameSpatialTierRate', ...
    'ValidTemporalTierPairs','SameTemporalTierCount','SameTemporalTierRate', ...
    'ValidAnatomyPairs','SameAnatomyCount','SameAnatomyRate', ...
    'BothDomainAssignedCount','BothDomainAssignedRate', ...
    'SharedDomainCount','SharedDomainAmongAllAcceptedRate', ...
    'SharedDomainGivenBothAssignedRate'});
end

function print_report(Out)
S = Out.Summary;
fprintf('\n============================================================\n');
fprintf('MATCHED COMPASS CHARACTERIZATION AGREEMENT\n');
fprintf('Component set: %s\n',Out.Options.ComponentSet);
fprintf('Mask mode: %s\n',Out.Options.MaskMode);
fprintf('Accepted spatial match: |r| >= %.2f\n',Out.Options.MatchThreshold);
fprintf('Functional-domain membership: %s\n',Out.Options.DomainMode);
fprintf(['Anatomy agreement: exact match among Cortex, SubcorticalGray, ' ...
    'Brainstem, Cerebellum, Ventricle, and WhiteMatter.\n']);
fprintf('Unavailable or unlabeled anatomy is excluded from that denominator.\n');
fprintf('============================================================\n\n');

coreColumns = {'RunA','RunB','AcceptedPairs','MedianAcceptedAbsCorr', ...
    'SamePriorityClassRate','SameTissueTierRate','SameSpatialTierRate', ...
    'SameTemporalTierRate','SameAnatomyRate'};
disp(S(:,coreColumns));

fprintf('\nFunctional-domain context (multi-membership aware)\n');
fprintf(['SharedDomainAmongAllAcceptedRate uses every accepted spatial pair; ' ...
    'SharedDomainGivenBothAssignedRate conditions on both components ' ...
    'having at least one domain.\n\n']);
domainColumns = {'RunA','RunB','BothDomainAssignedRate', ...
    'SharedDomainAmongAllAcceptedRate','SharedDomainGivenBothAssignedRate'};
disp(S(:,domainColumns));
end

function [rate,n,count] = agreement_rate(value,valid)
n = sum(valid);
count = sum(logical(value)&valid);
rate = safe_ratio(count,n);
end

function x = safe_ratio(numerator,denominator)
if denominator>0, x = numerator/denominator; else, x = NaN; end
end

function x = safe_median(values)
if isempty(values), x = NaN; else, x = median(values,'omitnan'); end
end

function c = priority_letter(value)
c = upper(strtrim(string(value)));
c = extractBefore(c+"_",2);
c(~ismember(c,["A","B","C","D","E"])) = "";
end

function name = result_name(R)
if isfield(R,'ResultsPrefix'), name = string(R.ResultsPrefix);
elseif isfield(R,'name'), name = string(R.name);
else, name = "COMPASS result";
end
end

function opts = option_defaults(opts,defaults)
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(opts,names{k}), opts.(names{k}) = defaults.(names{k}); end
end
end
