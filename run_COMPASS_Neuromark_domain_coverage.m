function Out = run_COMPASS_Neuromark_domain_coverage(COMPASS,opts)
%RUN_COMPASS_NEUROMARK_DOMAIN_COVERAGE Compare merged maps with NeuroMark.
% Expanded COMPASS memberships and supplied NeuroMark memberships are
% merged by union within the seven manuscript domains. The reported metric
% is Dice, calculated in the six-run mask after excluding voxels outside
% NeuroMark's intrinsic support.

arguments
    COMPASS struct
    opts (1,1) struct = struct()
end
opts = set_defaults(opts);
validate_required_options(opts);
runOrder = string(opts.RunOrder(:));

missing = runOrder(~isfield(COMPASS,cellstr(runOrder)));
if ~isempty(missing)
    error('COMPASS:MissingNeuromarkComparisonRuns', ...
        'Missing COMPASS runs: %s',strjoin(missing,', '));
end

Prepared = struct();
sixRunMask = [];
runMaskVoxels = zeros(numel(runOrder),1);
spatialSize = [];
for r = 1:numel(runOrder)
    key = char(runOrder(r));
    Prepared.(key) = ensure_assignment(COMPASS.(key),opts,key);
    mask = get_run_mask(Prepared.(key),key);
    if isempty(sixRunMask)
        spatialSize = size(mask);
        sixRunMask = true(spatialSize);
    elseif ~isequal(size(mask),spatialSize)
        error('COMPASS:NeuromarkComparisonGridMismatch', ...
            'Run %s does not share the common analysis grid.',key);
    end
    runMaskVoxels(r) = nnz(mask);
    sixRunMask = sixRunMask & mask;
end
if nnz(sixRunMask) < opts.MinFiniteVoxels
    error('COMPASS:EmptyNeuromarkComparisonMask', ...
        'The six-run functional-mask intersection is too small.');
end

loadOptions = struct( ...
    'ExpectedComponents',opts.ExpectedNeuromarkComponents, ...
    'AffineTolerance',opts.AffineTolerance, ...
    'PixelDimensionTolerance',opts.PixelDimensionTolerance, ...
    'MinSupportVoxels',opts.MinFiniteVoxels, ...
    'DomainOrder',opts.DomainOrder, ...
    'DomainAbbrev',opts.DomainAbbrev);
Reference = load_Neuromark_reference(opts.NeuromarkNiftiFile, ...
    opts.MembershipFile,opts.GridReferenceFile,loadOptions);
if ~isequal(double(Reference.SpatialSize),double(spatialSize))
    error('COMPASS:NeuromarkComparisonGridMismatch', ...
        'NeuroMark and COMPASS do not share the same spatial dimensions.');
end

analysisMask = sixRunMask & Reference.IntrinsicSupportAny;
excludedByReferenceSupport = nnz(sixRunMask & ~Reference.IntrinsicSupportAny);
if nnz(analysisMask) < opts.MinFiniteVoxels
    error('COMPASS:EmptyNeuromarkComparisonMask', ...
        'The final COMPASS--NeuroMark mask is too small.');
end

coverageOptions = struct( ...
    'ZThreshold',opts.ZThreshold, ...
    'MinFiniteVoxels',opts.MinFiniteVoxels, ...
    'DomainOrder',opts.DomainOrder, ...
    'DomainAbbrev',opts.DomainAbbrev, ...
    'Verbose',false);
CoverageByRun = struct();
for r = 1:numel(runOrder)
    key = char(runOrder(r));
    CoverageByRun.(key) = build_COMPASS_domain_coverage_maps( ...
        Prepared.(key),analysisMask,coverageOptions);
end
NeuromarkCoverage = build_Neuromark_domain_coverage_maps( ...
    Reference,analysisMask,coverageOptions);

nDomains = numel(opts.DomainOrder);
rows = cell(numel(runOrder)*nDomains,13);
summaryRows = cell(numel(runOrder),8);
cursor = 0;
for r = 1:numel(runOrder)
    runName = runOrder(r);
    [dataset,algorithm] = split_run(runName);
    runCoverage = CoverageByRun.(char(runName));
    dice = nan(nDomains,1);
    for d = 1:nDomains
        runSupport = logical(runCoverage.MergedSupport(:,:,:,d)) & analysisMask;
        referenceSupport = ...
            logical(NeuromarkCoverage.MergedSupport(:,:,:,d)) & analysisMask;
        runVoxels = nnz(runSupport);
        referenceVoxels = nnz(referenceSupport);
        intersection = nnz(runSupport & referenceSupport);
        dice(d) = safe_divide(2*intersection,runVoxels+referenceVoxels);
        cursor = cursor+1;
        rows(cursor,:) = {runName,dataset,algorithm, ...
            runCoverage.DomainOrder(d),runCoverage.DomainAbbrev(d), ...
            runCoverage.DomainTable.NumICsUsed(d), ...
            NeuromarkCoverage.DomainTable.NumICsUsed(d),runVoxels, ...
            referenceVoxels,intersection,dice(d),nnz(analysisMask), ...
            opts.ReferenceSupportMode};
    end
    summaryRows(r,:) = {runName,dataset,algorithm,nnz(analysisMask), ...
        sum(isfinite(dice)),sum(runCoverage.DomainTable.NumICsUsed), ...
        sum(NeuromarkCoverage.DomainTable.NumICsUsed), ...
        median(dice,'omitnan')};
end

DomainComparisonTable = cell2table(rows,'VariableNames',{ ...
    'Run','Dataset','Algorithm','Domain','Abbrev','RunComponents', ...
    'NeuromarkTemplates','RunActiveVoxels','NeuromarkActiveVoxels', ...
    'IntersectionVoxels','Dice','AnalysisMaskVoxels','ReferenceSupportMode'});
RunSummary = cell2table(summaryRows,'VariableNames',{ ...
    'Run','Dataset','Algorithm','AnalysisMaskVoxels','ValidDomains', ...
    'RunDomainMemberships','NeuromarkTemplates','MedianDice'});
RunMaskTable = table(runOrder,runMaskVoxels, ...
    'VariableNames',{'Run','FunctionalMaskVoxels'});

gridAudit = Reference.GridAudit;
MaskAudit = table(string(mat2str(spatialSize)),nnz(sixRunMask), ...
    nnz(Reference.IntrinsicSupportAny),nnz(Reference.IntrinsicSupportAll), ...
    opts.ReferenceSupportMode,excludedByReferenceSupport,nnz(analysisMask), ...
    gridAudit.MaxAffineDifference(1), ...
    gridAudit.MaxPixelDimensionDifference(1), ...
    'VariableNames',{'SpatialSize','SixRunCommonMaskVoxels', ...
    'NeuromarkAnyNonzeroSupportVoxels','NeuromarkAllNonzeroSupportVoxels', ...
    'ReferenceSupportMode','SixRunVoxelsExcludedByReferenceSupport', ...
    'AnalysisMaskVoxels','MaxAffineDifference','MaxPixelDimensionDifference'});

ReferenceMetadata = rmfield(Reference,{ ...
    'ic_data','IntrinsicSupportAny','IntrinsicSupportAll'});
Out = struct();
Out.RunOrder = runOrder;
Out.Options = opts;
Out.CoverageOptions = coverageOptions;
Out.AnalysisMask = analysisMask;
Out.SixRunCommonMask = sixRunMask;
Out.ReferenceMetadata = ReferenceMetadata;
Out.MaskAudit = MaskAudit;
Out.RunMaskTable = RunMaskTable;
Out.NeuromarkCoverage = NeuromarkCoverage;
Out.CoverageByRun = CoverageByRun;
Out.DomainComparisonTable = DomainComparisonTable;
Out.RunSummary = RunSummary;

if opts.PrintReport
    fprintf('\nCOMPASS VERSUS NEUROMARK MERGED-DOMAIN DICE\n');
    disp(RunSummary(:,{'Run','ValidDomains','MedianDice'}));
end
if strlength(opts.SaveDirectory) > 0
    save_outputs(Out,opts.SaveDirectory);
end
end

function opts = set_defaults(opts)
opts = set_default(opts,'RunOrder',[ ...
    "GSP_ERBM","GSP_InfoMax","BSNIP2_ERBM","BSNIP2_InfoMax", ...
    "HCP_ERBM","HCP_InfoMax"]);
opts = set_default(opts,'NeuromarkNiftiFile',"");
opts = set_default(opts,'MembershipFile',"");
opts = set_default(opts,'GridReferenceFile',"");
opts = set_default(opts,'ExpectedNeuromarkComponents',53);
opts = set_default(opts,'ZThreshold',1.96);
opts = set_default(opts,'MinFiniteVoxels',5);
opts = set_default(opts,'AffineTolerance',1e-6);
opts = set_default(opts,'PixelDimensionTolerance',1e-6);
opts = set_default(opts,'AutoAssignDomains',true);
opts = set_default(opts,'PrintReport',true);
opts = set_default(opts,'SaveDirectory',"");
opts = set_default(opts,'DomainOrder',[ ...
    "Subcortical","Auditory","Sensorimotor","Visual", ...
    "Cognitive Control","Default Mode","Cerebellar"]);
opts = set_default(opts,'DomainAbbrev',["SC","AU","SM","VI","CC","DM","CB"]);
opts = set_default(opts,'AssignmentOptions',struct());
opts.RunOrder = string(opts.RunOrder);
opts.NeuromarkNiftiFile = string(opts.NeuromarkNiftiFile);
opts.MembershipFile = string(opts.MembershipFile);
opts.GridReferenceFile = string(opts.GridReferenceFile);
opts.ReferenceSupportMode = "any-nonzero";
opts.AnalysisSetMode = "expanded";
opts.MergeMethod = "union";
opts.ZThresholdOperator = ">";
opts.SaveDirectory = string(opts.SaveDirectory);
end

function validate_required_options(opts)
if strlength(opts.NeuromarkNiftiFile) == 0, error('NeuromarkNiftiFile is required.'); end
if strlength(opts.MembershipFile) == 0, error('MembershipFile is required.'); end
if strlength(opts.GridReferenceFile) == 0
    error('GridReferenceFile is required for explicit affine validation.');
end
end

function S = set_default(S,field,value)
if ~isfield(S,field) || isempty(S.(field)), S.(field) = value; end
end

function R = ensure_assignment(R,opts,key)
hasAssignment = isfield(R,'FunctionalDomainAssignment') && ...
    isfield(R.FunctionalDomainAssignment,'LongTable') && ...
    istable(R.FunctionalDomainAssignment.LongTable) && ...
    ismember('Included', ...
        R.FunctionalDomainAssignment.LongTable.Properties.VariableNames);
if hasAssignment, return; end
if ~opts.AutoAssignDomains
    error('Run %s is missing expanded functional-domain assignments.',key);
end
assignmentOptions = opts.AssignmentOptions;
assignmentOptions.verbose = false;
assignmentOptions.attachToComponentPriorityTable = true;
[R,~] = assign_COMPASS_functional_domains(R,assignmentOptions);
end

function mask = get_run_mask(R,key)
if ~isfield(R,'func_mask') || isempty(R.func_mask)
    error('Run %s is missing func_mask.',key);
end
values = squeeze(R.func_mask);
if ndims(values) ~= 3, error('Run %s func_mask must be three-dimensional.',key); end
mask = isfinite(values) & values ~= 0;
end

function [dataset,algorithm] = split_run(runName)
parts = split(string(runName),"_");
dataset = parts(1);
algorithm = strjoin(parts(2:end),"_");
end

function value = safe_divide(numerator,denominator)
if denominator > 0, value = numerator/denominator; else, value = nan; end
end

function save_outputs(Out,saveDirectory)
saveDirectory = char(saveDirectory);
if ~isfolder(saveDirectory), mkdir(saveDirectory); end
save(fullfile(saveDirectory,'COMPASS_Neuromark_domain_coverage.mat'), ...
    'Out','-v7.3');
writetable(Out.DomainComparisonTable,fullfile(saveDirectory, ...
    'COMPASS_Neuromark_domain_comparisons.csv'));
writetable(Out.RunSummary,fullfile(saveDirectory, ...
    'COMPASS_Neuromark_run_summary.csv'));
writetable(Out.MaskAudit,fullfile(saveDirectory, ...
    'COMPASS_Neuromark_mask_audit.csv'));
writetable(Out.RunMaskTable,fullfile(saveDirectory, ...
    'COMPASS_Neuromark_run_masks.csv'));
writetable(Out.NeuromarkCoverage.DomainTable,fullfile(saveDirectory, ...
    'COMPASS_Neuromark_reference_domains.csv'));
fprintf('Saved COMPASS--NeuroMark coverage results to: %s\n',saveDirectory);
end
