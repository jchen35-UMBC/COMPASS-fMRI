function Out = run_COMPASS_domain_coverage_reproducibility(COMPASS,opts)
%RUN_COMPASS_DOMAIN_COVERAGE_REPRODUCIBILITY Compare reported domain maps.
% Components in the expanded analysis set are merged by union within each
% functional domain. Dice is calculated for the nine comparisons reported
% in the manuscript: three within-dataset ERBM--InfoMax comparisons and six
% within-algorithm, across-dataset comparisons.

arguments
    COMPASS struct
    opts (1,1) struct = struct()
end
opts = set_defaults(opts);
runOrder = string(opts.RunOrder(:));

missing = runOrder(~isfield(COMPASS,cellstr(runOrder)));
if ~isempty(missing)
    error('COMPASS:MissingCoverageRuns','Missing runs: %s',strjoin(missing,', '));
end

Prepared = struct();
sixRunMask = [];
spatialSize = [];
for r = 1:numel(runOrder)
    key = char(runOrder(r));
    Prepared.(key) = ensure_assignment(COMPASS.(key),opts,key);
    mask = logical(squeeze(Prepared.(key).func_mask));
    if isempty(sixRunMask)
        spatialSize = size(mask);
        sixRunMask = true(spatialSize);
    elseif ~isequal(size(mask),spatialSize)
        error('COMPASS:CoverageGridMismatch', ...
            'All requested functional masks must share a voxel grid.');
    end
    sixRunMask = sixRunMask & mask;
end
if nnz(sixRunMask) < opts.MinFiniteVoxels
    error('COMPASS:EmptyCoverageMask', ...
        'The all-run functional-mask intersection is empty or too small.');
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
        Prepared.(key),sixRunMask,coverageOptions);
end

specification = comparison_specification();
nDomains = numel(opts.DomainOrder);
rows = cell(height(specification)*nDomains,15);
summaryRows = cell(height(specification),9);
cursor = 0;
for p = 1:height(specification)
    runA = specification.RunA(p);
    runB = specification.RunB(p);
    coverageA = CoverageByRun.(char(runA));
    coverageB = CoverageByRun.(char(runB));
    dice = nan(nDomains,1);
    for d = 1:nDomains
        supportA = logical(coverageA.MergedSupport(:,:,:,d)) & sixRunMask;
        supportB = logical(coverageB.MergedSupport(:,:,:,d)) & sixRunMask;
        activeA = nnz(supportA);
        activeB = nnz(supportB);
        intersection = nnz(supportA & supportB);
        dice(d) = safe_divide(2*intersection,activeA+activeB);
        cursor = cursor+1;
        rows(cursor,:) = {runA,runB,specification.DatasetA(p), ...
            specification.AlgorithmA(p),specification.DatasetB(p), ...
            specification.AlgorithmB(p),specification.Relation(p), ...
            coverageA.DomainOrder(d),coverageA.DomainAbbrev(d), ...
            coverageA.DomainTable.NumICsUsed(d), ...
            coverageB.DomainTable.NumICsUsed(d),activeA,activeB, ...
            intersection,dice(d)};
    end
    summaryRows(p,:) = {runA,runB,specification.DatasetA(p), ...
        specification.AlgorithmA(p),specification.DatasetB(p), ...
        specification.AlgorithmB(p),specification.Relation(p), ...
        sum(isfinite(dice)),median(dice,'omitnan')};
end

DomainComparisonTable = cell2table(rows,'VariableNames',{ ...
    'RunA','RunB','DatasetA','AlgorithmA','DatasetB','AlgorithmB', ...
    'Relation','Domain','Abbrev','ComponentsA','ComponentsB', ...
    'ActiveVoxelsA','ActiveVoxelsB','IntersectionVoxels','Dice'});
PairSummary = cell2table(summaryRows,'VariableNames',{ ...
    'RunA','RunB','DatasetA','AlgorithmA','DatasetB','AlgorithmB', ...
    'Relation','ValidDomains','MedianDice'});

Out = struct();
Out.RunOrder = runOrder;
Out.Options = opts;
Out.CoverageOptions = coverageOptions;
Out.SixRunCommonMask = sixRunMask;
Out.SixRunCommonMaskVoxels = nnz(sixRunMask);
Out.CoverageByRun = CoverageByRun;
Out.DomainComparisonTable = DomainComparisonTable;
Out.PairSummary = PairSummary;

if opts.PrintReport
    fprintf('\nCOMPASS MERGED-DOMAIN DICE\n');
    disp(PairSummary(:,{'RunA','RunB','Relation','ValidDomains','MedianDice'}));
end
if strlength(opts.SaveDirectory) > 0
    save_outputs(Out,opts.SaveDirectory);
end
end

function opts = set_defaults(opts)
opts = set_default(opts,'RunOrder',[ ...
    "GSP_ERBM","GSP_InfoMax","BSNIP2_ERBM","BSNIP2_InfoMax", ...
    "HCP_ERBM","HCP_InfoMax"]);
opts = set_default(opts,'ZThreshold',1.96);
opts = set_default(opts,'MinFiniteVoxels',5);
opts = set_default(opts,'AutoAssignDomains',true);
opts = set_default(opts,'PrintReport',true);
opts = set_default(opts,'SaveDirectory',"");
opts = set_default(opts,'DomainOrder',[ ...
    "Subcortical","Auditory","Sensorimotor","Visual", ...
    "Cognitive Control","Default Mode","Cerebellar"]);
opts = set_default(opts,'DomainAbbrev',["SC","AU","SM","VI","CC","DM","CB"]);
opts = set_default(opts,'AssignmentOptions',struct());
opts.AnalysisSetMode = "expanded";
opts.MergeMethod = "union";
opts.MaskMode = "six-run-intersection";
opts.ZThresholdOperator = ">";
opts.SaveDirectory = string(opts.SaveDirectory);
opts.RunOrder = string(opts.RunOrder);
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

function specification = comparison_specification()
runA = ["GSP_ERBM";"BSNIP2_ERBM";"HCP_ERBM"; ...
    "GSP_ERBM";"GSP_ERBM";"BSNIP2_ERBM"; ...
    "GSP_InfoMax";"GSP_InfoMax";"BSNIP2_InfoMax"];
runB = ["GSP_InfoMax";"BSNIP2_InfoMax";"HCP_InfoMax"; ...
    "BSNIP2_ERBM";"HCP_ERBM";"HCP_ERBM"; ...
    "BSNIP2_InfoMax";"HCP_InfoMax";"HCP_InfoMax"];
datasetA = ["GSP";"BSNIP2";"HCP";"GSP";"GSP";"BSNIP2"; ...
    "GSP";"GSP";"BSNIP2"];
datasetB = ["GSP";"BSNIP2";"HCP";"BSNIP2";"HCP";"HCP"; ...
    "BSNIP2";"HCP";"HCP"];
algorithmA = [repmat("ERBM",6,1);repmat("InfoMax",3,1)];
algorithmB = [repmat("InfoMax",3,1);repmat("ERBM",3,1); ...
    repmat("InfoMax",3,1)];
relation = [repmat("within-dataset / across-algorithm",3,1); ...
    repmat("within-algorithm / across-dataset",6,1)];
specification = table(runA,runB,datasetA,algorithmA,datasetB,algorithmB, ...
    relation,'VariableNames',{'RunA','RunB','DatasetA','AlgorithmA', ...
    'DatasetB','AlgorithmB','Relation'});
end

function value = safe_divide(numerator,denominator)
if denominator > 0, value = numerator/denominator; else, value = nan; end
end

function save_outputs(Out,saveDirectory)
saveDirectory = char(saveDirectory);
if ~isfolder(saveDirectory), mkdir(saveDirectory); end
save(fullfile(saveDirectory,'COMPASS_domain_coverage_reproducibility.mat'), ...
    'Out','-v7.3');
writetable(Out.DomainComparisonTable,fullfile(saveDirectory, ...
    'COMPASS_domain_coverage_primary_comparisons.csv'));
writetable(Out.PairSummary,fullfile(saveDirectory, ...
    'COMPASS_domain_coverage_pair_summary.csv'));
fprintf('Saved domain-coverage results to: %s\n',saveDirectory);
end
