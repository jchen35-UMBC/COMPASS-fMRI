function [R, DomainAssign] = assign_COMPASS_functional_domains(R, opts)
% assign_COMPASS_functional_domains
%
% Assign COMPASS-fMRI components to the reported expanded domain set.
%
% This function is meant to be run once after the main COMPASS-fMRI pipeline.
% Later scripts can then reuse the same domain-membership table instead of
% recalculating domain logic in multiple places.
%
% Required input:
%   R    COMPASS result struct, for example GSP, BSNIP2, or HCP.
%        Expected fields:
%          R.ComponentPriorityTable
%          R.AnatomicalEval.Tables.Anatomy or R.T_anatomy
%
% Optional input:
%   opts Options struct. See set_default_opts() below.
%
% Main outputs:
%   R.FunctionalDomainAssignment     Stored copy of all assignment results
%   R.ComponentPriorityTable         Optionally augmented with domain columns
%   DomainAssign.WideTable           One row per component
%   DomainAssign.LongTable           One row per component-domain pair
%   DomainAssign.DomainSummary       One row per domain
%   DomainAssign.DomainComponentIDs  Struct of selected ICs by domain
%
% Typical use:
%   opts = struct();
%   opts.minEnergyDomainCoverage = 0.25;
%   opts.minActivationDomainCoverage = 0.25;
%   opts.expandedMinDomainCoverage = 0.25;
%
%   [GSP, GSP_Domains] = assign_COMPASS_functional_domains(GSP, opts);
%   [BSNIP2, BSNIP2_Domains] = assign_COMPASS_functional_domains(BSNIP2, opts);
%
% To get all Visual components retained for domain-level analysis:
%   visualICs = GSP.FunctionalDomainAssignment.DomainComponentIDs.VI;
%
% To inspect all included domain rows:
%   T = GSP.FunctionalDomainAssignment.LongTable;
%   T(T.Included,:)

if nargin < 2 || isempty(opts)
    opts = struct();
end
opts = set_default_opts(opts);

T = get_component_table(R);
N = height(T);

if N == 0
    error('Component table is empty.');
end

nD = numel(opts.domainOrder);

% Component-level fields used for filtering.
IC = double(T.IC(:));
PriorityClass = get_string_col(T, 'PriorityClass', "");
CandidateTrack = get_string_col(T, 'CandidateTrack', "");
TissueTier = get_numeric_col(T, 'TissueTier', inf(N,1));
SpatialTier = get_numeric_col(T, 'SpatialTier', inf(N,1));
TemporalTier = get_numeric_col(T, 'TemporalTier', inf(N,1));
requiresBoth = max([TissueTier, SpatialTier, TemporalTier],[],2) >= 3;
hasFullOverlap = isfield(R,'AnatomicalEval') && ...
    isfield(R.AnatomicalEval,'AllenDomains');
HardAnatomyFlag = get_hard_anatomy_flag(T);
VentricleEnergyFrac = get_numeric_col(T, 'VentricleEnergyFrac', zeros(N,1));

% Domain-label fields are produced by evaluate_COMPASS_anatomy.
EnergyLabel = get_string_col(T, opts.energyDomainVar, "");
EnergyCoverageRaw = get_numeric_col(T, opts.energyCoverageVar, nan(N,1));
ActivationLabel = get_string_col(T, opts.activationDomainVar, "");
ActivationCoverageRaw = get_numeric_col(T, opts.activationCoverageVar, nan(N,1));
% Long-format table values.
Long_IC = [];
Long_Domain = strings(0,1);
Long_Abbrev = strings(0,1);
Long_PriorityClass = strings(0,1);
Long_CandidateTrack = strings(0,1);
Long_TissueTier = [];
Long_SpatialTier = [];
Long_TemporalTier = [];
Long_HardAnatomyFlag = false(0,1);
Long_VentricleEnergyFrac = [];
Long_EnergyLabel = strings(0,1);
Long_ActivationLabel = strings(0,1);
Long_EnergyCoverageForDomain = [];
Long_ActivationCoverageForDomain = [];
Long_EnergyPass = false(0,1);
Long_ActivationPass = false(0,1);
Long_DomainPass = false(0,1);
Long_DomainStrength = [];
Long_PassesQuality = false(0,1);
Long_CleanCMember = false(0,1);
Long_CongruentDMember = false(0,1);
Long_Included = false(0,1);
Long_MembershipReason = strings(0,1);
Long_IncludeReason = strings(0,1);

DomainComponentIDs = struct();

% Wide-format component arrays.
DomainKeepAny = false(N,1);
NumIncludedDomains = zeros(N,1);
IncludedDomains = strings(N,1);
IncludedDomainAbbrev = strings(N,1);
IncludedReasons = strings(N,1);
DomainPassAny = false(N,1);
NumPassedDomains = zeros(N,1);
PassedDomains = strings(N,1);

DomainPassMat = false(N,nD);
IncludedMat = false(N,nD);
DomainStrengthMat = nan(N,nD);

for d = 1:nD
    domainName = string(opts.domainOrder(d));
    abbrev = string(opts.domainAbbrev(d));
    safeAbbrev = matlab.lang.makeValidName(char(abbrev));

    [domainPass, membershipReason, domainStrength, ...
        passesQuality, energyPass, activationPass, ...
        energyCovForDomain, activationCovForDomain] = ...
        evaluate_domain_membership( ...
            domainName, PriorityClass, TissueTier, SpatialTier, ...
            HardAnatomyFlag, VentricleEnergyFrac, ...
            EnergyLabel, EnergyCoverageRaw, ActivationLabel, ActivationCoverageRaw, opts);

    corroborated = energyPass & activationPass;
    if hasFullOverlap
        atlas = R.AnatomicalEval.AllenDomains;
        atlasColumn = find(string(atlas.Labels(:)) == domainName);
        assert(isscalar(atlasColumn),'Expected one atlas column for domain %s.',domainName);
        corroborated = atlas.EnergyFracTotal(IC,atlasColumn) >= opts.minEnergyDomainCoverage & ...
            atlas.ActivationFracTotal(IC,atlasColumn) >= opts.minActivationDomainCoverage;
    end
    selectionPass = domainPass & (~requiresBoth | corroborated);
    [included, includeReason, cleanCMember, congruentDMember] = select_analysis_set( ...
        domainName, PriorityClass, CandidateTrack, selectionPass, ...
        passesQuality);
    includeReason(domainPass & ~selectionPass) = "needs both overlap measures";

    DomainPassMat(:,d) = domainPass;
    IncludedMat(:,d) = included;
    DomainStrengthMat(:,d) = domainStrength;

    DomainComponentIDs.(safeAbbrev) = IC(included).';

    for i = 1:N
        if domainPass(i)
            DomainPassAny(i) = true;
            NumPassedDomains(i) = NumPassedDomains(i) + 1;
            PassedDomains(i) = append_list_string(PassedDomains(i), domainName);
        end
        if included(i)
            DomainKeepAny(i) = true;
            NumIncludedDomains(i) = NumIncludedDomains(i) + 1;
            IncludedDomains(i) = append_list_string(IncludedDomains(i), domainName);
            IncludedDomainAbbrev(i) = append_list_string(IncludedDomainAbbrev(i), abbrev);
            IncludedReasons(i) = append_list_string(IncludedReasons(i), includeReason(i));
        end
    end

    Long_IC = [Long_IC; IC]; %#ok<AGROW>
    Long_Domain = [Long_Domain; repmat(domainName,N,1)]; %#ok<AGROW>
    Long_Abbrev = [Long_Abbrev; repmat(abbrev,N,1)]; %#ok<AGROW>
    Long_PriorityClass = [Long_PriorityClass; PriorityClass]; %#ok<AGROW>
    Long_CandidateTrack = [Long_CandidateTrack; CandidateTrack]; %#ok<AGROW>
    Long_TissueTier = [Long_TissueTier; TissueTier]; %#ok<AGROW>
    Long_SpatialTier = [Long_SpatialTier; SpatialTier]; %#ok<AGROW>
    Long_TemporalTier = [Long_TemporalTier; TemporalTier]; %#ok<AGROW>
    Long_HardAnatomyFlag = [Long_HardAnatomyFlag; HardAnatomyFlag]; %#ok<AGROW>
    Long_VentricleEnergyFrac = [Long_VentricleEnergyFrac; VentricleEnergyFrac]; %#ok<AGROW>
    Long_EnergyLabel = [Long_EnergyLabel; EnergyLabel]; %#ok<AGROW>
    Long_ActivationLabel = [Long_ActivationLabel; ActivationLabel]; %#ok<AGROW>
    Long_EnergyCoverageForDomain = [Long_EnergyCoverageForDomain; energyCovForDomain]; %#ok<AGROW>
    Long_ActivationCoverageForDomain = [Long_ActivationCoverageForDomain; activationCovForDomain]; %#ok<AGROW>
    Long_EnergyPass = [Long_EnergyPass; energyPass]; %#ok<AGROW>
    Long_ActivationPass = [Long_ActivationPass; activationPass]; %#ok<AGROW>
    Long_DomainPass = [Long_DomainPass; domainPass]; %#ok<AGROW>
    Long_DomainStrength = [Long_DomainStrength; domainStrength]; %#ok<AGROW>
    Long_PassesQuality = [Long_PassesQuality; passesQuality]; %#ok<AGROW>
    Long_CleanCMember = [Long_CleanCMember; cleanCMember]; %#ok<AGROW>
    Long_CongruentDMember = [Long_CongruentDMember; congruentDMember]; %#ok<AGROW>
    Long_Included = [Long_Included; included]; %#ok<AGROW>
    Long_MembershipReason = [Long_MembershipReason; membershipReason]; %#ok<AGROW>
    Long_IncludeReason = [Long_IncludeReason; includeReason]; %#ok<AGROW>
end

LongTable = table( ...
    Long_IC, Long_Domain, Long_Abbrev, Long_PriorityClass, Long_CandidateTrack, ...
    Long_TissueTier, Long_SpatialTier, Long_TemporalTier, ...
    Long_HardAnatomyFlag, Long_VentricleEnergyFrac, ...
    Long_EnergyLabel, Long_ActivationLabel, ...
    Long_EnergyCoverageForDomain, Long_ActivationCoverageForDomain, ...
    Long_EnergyPass, Long_ActivationPass, ...
    Long_DomainPass, Long_DomainStrength, Long_PassesQuality, ...
    Long_CleanCMember, Long_CongruentDMember, Long_Included, ...
    Long_MembershipReason, Long_IncludeReason, ...
    'VariableNames', { ...
        'IC','Domain','Abbrev','PriorityClass','CandidateTrack', ...
        'TissueTier','SpatialTier','TemporalTier', ...
        'HardAnatomyFlag','VentricleEnergyFrac', ...
        'EnergyLabel','ActivationLabel', ...
        'EnergyCoverageForDomain','ActivationCoverageForDomain', ...
        'EnergyPass','ActivationPass', ...
        'DomainPass','DomainStrength','PassesQuality', ...
        'CleanCMember','CongruentDMember','Included', ...
        'MembershipReason','IncludeReason'});

WideTable = table(IC, PriorityClass, TissueTier, SpatialTier, TemporalTier, ...
    HardAnatomyFlag, VentricleEnergyFrac, ...
    DomainPassAny, NumPassedDomains, PassedDomains, ...
    DomainKeepAny, NumIncludedDomains, IncludedDomains, IncludedDomainAbbrev, IncludedReasons);

for d = 1:nD
    abbrev = string(opts.domainAbbrev(d));
    safeAbbrev = matlab.lang.makeValidName(char(abbrev));
    WideTable.(sprintf('Pass_%s', safeAbbrev)) = DomainPassMat(:,d);
    WideTable.(sprintf('In_%s', safeAbbrev)) = IncludedMat(:,d);
    WideTable.(sprintf('Strength_%s', safeAbbrev)) = DomainStrengthMat(:,d);
end

DomainSummary = build_domain_summary(LongTable, opts);
DomainAssign = struct();
DomainAssign.Options = opts;
DomainAssign.WideTable = WideTable;
DomainAssign.LongTable = LongTable;
DomainAssign.DomainSummary = DomainSummary;
DomainAssign.DomainComponentIDs = DomainComponentIDs;
DomainAssign.DomainPassMatrix = DomainPassMat;
DomainAssign.IncludedMatrix = IncludedMat;
DomainAssign.DomainStrengthMatrix = DomainStrengthMat;
DomainAssign.DomainOrder = opts.domainOrder;
DomainAssign.DomainAbbrev = opts.domainAbbrev;

R.FunctionalDomainAssignment = DomainAssign;

if opts.attachToComponentPriorityTable
    R.ComponentPriorityTable = attach_domain_columns_to_priority_table(R.ComponentPriorityTable, WideTable);
end

if opts.verbose
    fprintf('\nCOMPASS functional-domain assignment\n');
    fprintf('Domain set: %s\n', opts.domainSet);
    fprintf('Analysis set: expanded\n');
    fprintf('Energy threshold: %.3f\n', opts.minEnergyDomainCoverage);
    fprintf('Activation threshold: %.3f\n', opts.minActivationDomainCoverage);
    fprintf('Expanded quality threshold: %.3f\n\n', opts.expandedMinDomainCoverage);
    disp(DomainSummary);
end

if isfield(opts, 'saveFile') && ~isempty(opts.saveFile)
    save(opts.saveFile, 'DomainAssign', '-v7.3');
    if opts.verbose
        fprintf('Saved domain assignment: %s\n', opts.saveFile);
    end
end
end

% ========================================================================
% Main membership logic
% ========================================================================
function [domainPass, membershipReason, domainStrength, ...
    passesQuality, energyPass, activationPass, ...
    energyCovForDomain, activationCovForDomain] = ...
    evaluate_domain_membership( ...
        domainName, PriorityClass, TissueTier, SpatialTier, ...
        HardAnatomyFlag, VentricleEnergyFrac, ...
        EnergyLabel, EnergyCoverageRaw, ActivationLabel, ActivationCoverageRaw, opts)

N = numel(PriorityClass);

energyLabelMatch = EnergyLabel == domainName;
activationLabelMatch = ActivationLabel == domainName;
energyCovForDomain = nan(N,1);
activationCovForDomain = nan(N,1);

energyCovForDomain(energyLabelMatch) = EnergyCoverageRaw(energyLabelMatch);
activationCovForDomain(activationLabelMatch) = ActivationCoverageRaw(activationLabelMatch);
energyPass = energyLabelMatch & EnergyCoverageRaw >= opts.minEnergyDomainCoverage;
activationPass = activationLabelMatch & ActivationCoverageRaw >= opts.minActivationDomainCoverage;

domainPass = energyPass | activationPass;
domainStrength = max_ignore_nan([energyCovForDomain, activationCovForDomain]);
membershipReason = strings(N,1);
membershipReason(~domainPass) = "none";
membershipReason(energyPass & ~activationPass) = "energy";
membershipReason(~energyPass & activationPass) = "activation";
membershipReason(energyPass & activationPass) = "energy+activation";

passesQuality = TissueTier <= opts.maxAllowedTier & ...
                SpatialTier <= opts.maxAllowedTier & ...
                VentricleEnergyFrac < opts.maxVentricleEnergy & ...
                domainStrength >= opts.expandedMinDomainCoverage;

if opts.excludeHardAnatomyInExpanded
    passesQuality = passesQuality & ~HardAnatomyFlag;
end

end

% ========================================================================
% Defaults
% ========================================================================
function opts = set_default_opts(opts)
referenceConfig = make_COMPASS_reference_config();
domainPolicy = referenceConfig.Domain;

opts = set_default(opts, 'domainSet', "Allen7");
opts = set_default(opts, 'domainOrder', ["Subcortical", "Auditory", "Sensorimotor", "Visual", "Cognitive Control", "Default Mode", "Cerebellar"]);
opts = set_default(opts, 'domainAbbrev', ["SC", "AU", "SM", "VI", "CC", "DM", "CB"]);

opts = set_default(opts, 'energyDomainVar', "DominantAllenDomain_Energy");
opts = set_default(opts, 'energyCoverageVar', "DominantAllenDomainEnergyFracTotal_EnergyLabel");
opts = set_default(opts, 'minEnergyDomainCoverage', ...
    domainPolicy.minEnergyDomainCoverage);

opts = set_default(opts, 'activationDomainVar', "DominantAllenDomain_Activation");
opts = set_default(opts, 'activationCoverageVar', "DominantAllenDomainActivationFracTotal_ActivationLabel");
opts = set_default(opts, 'minActivationDomainCoverage', ...
    domainPolicy.minActivationDomainCoverage);

% Quality filters for C/D in the expanded set.
opts = set_default(opts, 'expandedMinDomainCoverage', ...
    domainPolicy.expandedMinDomainCoverage);
opts = set_default(opts, 'maxAllowedTier', domainPolicy.maxAllowedTier);
opts = set_default(opts, 'maxVentricleEnergy', ...
    domainPolicy.maxVentricleEnergy);
opts = set_default(opts, 'excludeHardAnatomyInExpanded', ...
    domainPolicy.excludeHardAnatomyInExpanded);

% Output behavior.
opts = set_default(opts, 'attachToComponentPriorityTable', true);
opts = set_default(opts, 'verbose', true);
end

function opts = set_default(opts, field, value)
if ~isfield(opts, field) || isempty(opts.(field))
    opts.(field) = value;
end
end

function [included, reason, cleanCMember, congruentDMember] = select_analysis_set( ...
    domainName, priorityClass, candidateTrack, domainPass, passesQuality)

isA = startsWith(priorityClass,"A");
isB = startsWith(priorityClass,"B");
isC = startsWith(priorityClass,"C");
isD = startsWith(priorityClass,"D");
isE = startsWith(priorityClass,"E");
abMember = domainPass & (isA | isB);
cleanCMember = domainPass & isC & passesQuality;

track = lower(strtrim(string(candidateTrack)));
specialDomainAgrees = ...
    (domainName == "Subcortical" & track == "subcortical") | ...
    (domainName == "Cerebellar" & track == "cerebellar");
congruentDMember = domainPass & isD & passesQuality & specialDomainAgrees;
included = abMember | cleanCMember | congruentDMember;
reason = repmat("excluded",numel(domainPass),1);
reason(included & (isA|isB)) = "A/B domain pass";
reason(included & cleanCMember) = "quality-filtered C";
reason(included & congruentDMember) = "anatomically congruent D";
reason(domainPass & isC & ~cleanCMember) = "C failed quality filter";
reason(domainPass & isD & ~congruentDMember) = "D anatomy/domain mismatch or quality fail";
reason(domainPass & isE) = "E excluded";

reason(~domainPass) = "no domain pass";
end

% ========================================================================
% Tables and component fields
% ========================================================================
function T = get_component_table(R)
if ~isfield(R, 'ComponentPriorityTable') || ~istable(R.ComponentPriorityTable)
    error('R.ComponentPriorityTable is required. Classify components first.');
end

T = R.ComponentPriorityTable;
if ~any(strcmp(T.Properties.VariableNames, 'IC'))
    T.IC = (1:height(T)).';
end
T.IC = double(T.IC);

A = [];
if isfield(R, 'AnatomicalEval') && isfield(R.AnatomicalEval, 'Tables') && ...
        isfield(R.AnatomicalEval.Tables, 'Anatomy') && istable(R.AnatomicalEval.Tables.Anatomy)
    A = R.AnatomicalEval.Tables.Anatomy;
elseif isfield(R, 'T_anatomy') && istable(R.T_anatomy)
    A = R.T_anatomy;
end

if ~isempty(A)
    if ~any(strcmp(A.Properties.VariableNames, 'IC'))
        A.IC = (1:height(A)).';
    end
    A.IC = double(A.IC);

    missingVars = setdiff(A.Properties.VariableNames, T.Properties.VariableNames);
    missingVars = setdiff(missingVars, {'IC'});

    if ~isempty(missingVars)
        T = join(T, A(:, [{'IC'}, missingVars]), 'Keys', 'IC');
    end
end
end

function x = get_string_col(T, varName, defaultValue)
varName = char(varName);
if any(strcmp(T.Properties.VariableNames, varName))
    x = string(T.(varName));
else
    x = repmat(string(defaultValue), height(T), 1);
end
x = x(:);
end

function x = get_numeric_col(T, varName, defaultValue)
varName = char(varName);
if any(strcmp(T.Properties.VariableNames, varName))
    x = T.(varName);
    if iscell(x)
        x = str2double(string(x));
    elseif isstring(x) || ischar(x)
        x = str2double(string(x));
    else
        x = double(x);
    end
else
    x = defaultValue;
end
x = x(:);
end

function x = get_logical_col(T, varName, defaultValue)
varName = char(varName);
if any(strcmp(T.Properties.VariableNames, varName))
    raw = T.(varName);
    if islogical(raw)
        x = raw;
    elseif isnumeric(raw)
        x = raw ~= 0;
    else
        x = string(raw) == "true" | string(raw) == "1";
    end
else
    x = defaultValue;
end
x = x(:);
end

function HardAnatomyFlag = get_hard_anatomy_flag(T)
N = height(T);
if any(strcmp(T.Properties.VariableNames, 'HardAnatomyFlag'))
    HardAnatomyFlag = get_logical_col(T, 'HardAnatomyFlag', false(N,1));
    return;
end

flagNames = { ...
    'TinyPosteriorFossaFlag', ...
    'TinyBrainstemLikeFlag', ...
    'TinyCerebellumLikeFlag', ...
    'VentricleAdjacentFlag', ...
    'InferiorFocalFlag'};

HardAnatomyFlag = false(N,1);
for k = 1:numel(flagNames)
    HardAnatomyFlag = HardAnatomyFlag | get_logical_col(T, flagNames{k}, false(N,1));
end
end

function PriorityTable = attach_domain_columns_to_priority_table(PriorityTable, DomainWide)
if ~any(strcmp(PriorityTable.Properties.VariableNames, 'IC'))
    PriorityTable.IC = (1:height(PriorityTable)).';
end
PriorityTable.IC = double(PriorityTable.IC);

baseVars = {'IC','PriorityClass','TissueTier','SpatialTier','TemporalTier', ...
            'HardAnatomyFlag','VentricleEnergyFrac'};
addVars = setdiff(DomainWide.Properties.VariableNames, baseVars, 'stable');

% Remove old domain-assignment columns before attaching new ones.
for k = 1:numel(addVars)
    v = addVars{k};
    if any(strcmp(PriorityTable.Properties.VariableNames, v))
        PriorityTable.(v) = [];
    end
end

PriorityTable.OriginalDomainAssignOrder = (1:height(PriorityTable)).';
PriorityTable = join(PriorityTable, DomainWide(:, [{'IC'}, addVars]), 'Keys', 'IC');
PriorityTable = sortrows(PriorityTable, 'OriginalDomainAssignOrder');
PriorityTable.OriginalDomainAssignOrder = [];
end

function DomainSummary = build_domain_summary(LongTable, opts, keepVariable)
if nargin < 3 || isempty(keepVariable)
    keepVariable = 'Included';
end
if ~ismember(keepVariable,LongTable.Properties.VariableNames)
    error('Unknown domain-analysis set column: %s.',keepVariable);
end
nD = numel(opts.domainOrder);
Domain = strings(nD,1);
Abbrev = strings(nD,1);
NumDomainPass = zeros(nD,1);
NumIncluded = zeros(nD,1);
IncludedICs = strings(nD,1);
NumA = zeros(nD,1);
NumB = zeros(nD,1);
NumC = zeros(nD,1);
NumD = zeros(nD,1);
MedianStrength = nan(nD,1);

for d = 1:nD
    dom = string(opts.domainOrder(d));
    abbr = string(opts.domainAbbrev(d));
    rows = LongTable.Domain == dom;
    inc = rows & logical(LongTable.(keepVariable));

    Domain(d) = dom;
    Abbrev(d) = abbr;
    NumDomainPass(d) = sum(rows & LongTable.DomainPass);
    NumIncluded(d) = sum(inc);
    IncludedICs(d) = join(string(LongTable.IC(inc).'), ",");

    pc = LongTable.PriorityClass(inc);
    NumA(d) = sum(startsWith(pc, "A"));
    NumB(d) = sum(startsWith(pc, "B"));
    NumC(d) = sum(startsWith(pc, "C"));
    NumD(d) = sum(startsWith(pc, "D"));

    s = LongTable.DomainStrength(inc);
    s = s(isfinite(s));
    if ~isempty(s)
        MedianStrength(d) = median(s);
    end
end

DomainSummary = table(Domain, Abbrev, NumDomainPass, NumIncluded, ...
    NumA, NumB, NumC, NumD, MedianStrength, IncludedICs);
DomainSummary.AnalysisSet = repmat(string(keepVariable),height(DomainSummary),1);
end

% ========================================================================
% Small helpers
% ========================================================================
function s = append_list_string(s, item)
if strlength(s) == 0
    s = string(item);
else
    s = s + ";" + string(item);
end
end

function out = max_ignore_nan(M)
out = nan(size(M,1),1);
for i = 1:size(M,1)
    row = M(i,:);
    row = row(isfinite(row));
    if ~isempty(row)
        out(i) = max(row);
    end
end
end
