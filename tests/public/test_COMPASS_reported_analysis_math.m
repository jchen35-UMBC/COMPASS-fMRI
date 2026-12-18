function tests = test_COMPASS_reported_analysis_math
%TEST_COMPASS_REPORTED_ANALYSIS_MATH Known-answer manuscript calculations.
tests = functiontests(localfunctions);
end

function testTemplateFidelityAndSignAlignment(testCase)
templates = standardize_rows([1 2 4 8; 8 3 2 1]);
subjectMaps = [templates(1,:); -templates(2,:)];

[signed,absolute,aligned] = compare_COMPASS_template_maps( ...
    subjectMaps,templates);

verifyEqual(testCase,signed,[1 -1],'AbsTol',1e-12);
verifyEqual(testCase,absolute,[1 1],'AbsTol',1e-12);
verifyEqual(testCase,aligned,templates,'AbsTol',1e-12);
end

function testMergedDomainDiceUsesTwiceIntersectionOverTotalSupport(testCase)
dims = [5 5 5];
supportA = [2 2 2;3 3 3];
supportB = [3 3 3;4 4 4];
runKeys = ["GSP_ERBM","GSP_InfoMax","BSNIP2_ERBM", ...
    "BSNIP2_InfoMax","HCP_ERBM","HCP_InfoMax"];
COMPASS = struct();
for k = 1:numel(runKeys)
    if endsWith(runKeys(k),"ERBM")
        support = supportA;
    else
        support = supportB;
    end
    COMPASS.(runKeys(k)) = coverage_result(runKeys(k),dims,support);
end

options = struct('RunOrder',runKeys,'DomainOrder',"Visual", ...
    'DomainAbbrev',"VI",'ZThreshold',1,'MinFiniteVoxels',5, ...
    'AutoAssignDomains',false,'PrintReport',false);
out = run_COMPASS_domain_coverage_reproducibility(COMPASS,options);
row = out.DomainComparisonTable.RunA == "GSP_ERBM" & ...
    out.DomainComparisonTable.RunB == "GSP_InfoMax";

verifyEqual(testCase,out.DomainComparisonTable.ActiveVoxelsA(row),2);
verifyEqual(testCase,out.DomainComparisonTable.ActiveVoxelsB(row),2);
verifyEqual(testCase,out.DomainComparisonTable.IntersectionVoxels(row),1);
verifyEqual(testCase,out.DomainComparisonTable.Dice(row),0.5, ...
    'AbsTol',1e-12);
verifyEqual(testCase,out.PairSummary.MedianDice(1),0.5,'AbsTol',1e-12);
end

function testAgreementRatesUseAcceptedAndConditionalDenominators(testCase)
runKeys = ["GSP_ERBM","GSP_InfoMax","BSNIP2_ERBM", ...
    "BSNIP2_InfoMax","HCP_ERBM","HCP_InfoMax"];
domains = ["Visual","Auditory","Sensorimotor"];
membershipA = logical([1 0 0;0 1 0;0 0 0;1 0 0]);
membershipB = logical([1 0 0;0 0 1;0 0 0;1 0 0]);

COMPASS = struct();
for k = 1:numel(runKeys)
    membership = membershipA;
    if runKeys(k) == "GSP_InfoMax"
        membership = membershipB;
    end
    COMPASS.(runKeys(k)) = agreement_result(runKeys(k),domains,membership);
end

pairs = { ...
    'GSP_ERBM','GSP_InfoMax';'BSNIP2_ERBM','BSNIP2_InfoMax'; ...
    'HCP_ERBM','HCP_InfoMax';'GSP_ERBM','BSNIP2_ERBM'; ...
    'GSP_ERBM','HCP_ERBM';'BSNIP2_ERBM','HCP_ERBM'; ...
    'GSP_InfoMax','BSNIP2_InfoMax'; ...
    'GSP_InfoMax','HCP_InfoMax'; ...
    'BSNIP2_InfoMax','HCP_InfoMax'};
reproducibility = struct('Comparisons',struct());
for k = 1:size(pairs,1)
    rep = struct();
    rep.RunA = string(pairs{k,1});
    rep.RunB = string(pairs{k,2});
    rep.Options = struct('ComponentSet',"all");
    rep.MaskMode = "six-run-intersection";
    rep.MatchTable = agreement_match_table(rep.RunA,rep.RunB);
    reproducibility.Comparisons.(sprintf('pair_%02d',k)) = rep;
end

out = run_COMPASS_matched_characterization_agreement( ...
    COMPASS,reproducibility,struct('PrintReport',false));
summary = out.Summary(out.Summary.RunA == "GSP_ERBM" & ...
    out.Summary.RunB == "GSP_InfoMax",:);

verifyEqual(testCase,summary.AcceptedPairs,3);
verifyEqual(testCase,summary.SamePriorityClassCount,2);
verifyEqual(testCase,summary.SamePriorityClassRate,2/3,'AbsTol',1e-12);
verifyEqual(testCase,summary.BothDomainAssignedCount,2);
verifyEqual(testCase,summary.BothDomainAssignedRate,2/3,'AbsTol',1e-12);
verifyEqual(testCase,summary.SharedDomainCount,1);
verifyEqual(testCase,summary.SharedDomainAmongAllAcceptedRate,1/3, ...
    'AbsTol',1e-12);
verifyEqual(testCase,summary.SharedDomainGivenBothAssignedRate,1/2, ...
    'AbsTol',1e-12);
end

function testFisherZGroupMeanMatchesDirectCalculation(testCase)
root = tempname;
mkdir(root);
cleanup = onCleanup(@() remove_fixture(root));

componentCount = 54;
timepoints = 40;
rngState = rng;
rngCleanup = onCleanup(@() rng(rngState));
rng(431,'twister');
timecourses1 = randn(timepoints,componentCount);
timecourses2 = randn(timepoints,componentCount);
timecourses2(:,2) = 0.7*timecourses2(:,1) + ...
    0.3*timecourses2(:,2);

write_timecourses(root,1,timecourses1);
write_timecourses(root,2,timecourses2);
write_component_audit(root,componentCount);

data = collect_COMPASS_selected_connectivity_heatmap_data( ...
    TemplateUtilityRoot=string(root), ...
    SubjectTimecourseDirectory=string(root), ...
    ExpectedSubjects=2,LinearDetrend=false);

% The fixture is stored as single-precision NIfTI, so derive the oracle
% from those stored values rather than the pre-write double arrays.
stored1 = double(single(timecourses1));
stored2 = double(single(timecourses2));
r1 = direct_pearson(stored1(:,1),stored1(:,2));
r2 = direct_pearson(stored2(:,1),stored2(:,2));
clipped = max(-1+1e-7,min(1-1e-7,[r1 r2]));
expected = tanh(mean(atanh(clipped)));
verifyEqual(testCase,data.GroupMeanFNCROriginalOrder(1,2),expected, ...
    'AbsTol',1e-12);
verifyEqual(testCase,data.Subjects,2);
verifyFalse(testCase,isfield(data,'Groups'));

clear rngCleanup cleanup;
end

function testFNCSubsetsAverageTheAssignedSubjects(testCase)
root = string(tempname);
mkdir(root);
cleanup = onCleanup(@() remove_fixture(root));
stream = RandStream('mt19937ar','Seed',863);
componentCount = 54;
subjectCount = 7;
for subjectIndex = 1:subjectCount
    write_timecourses(root,subjectIndex,randn(stream,40,componentCount));
end
write_component_audit(root,componentCount);

batchDirectory = fullfile(root,"MOOICARBatches");
mkdir(batchDirectory);
subjectIndices = (1:subjectCount)';
sites = ["A";"A";"A";"B";"B";"B";"C"];
Batch.SubjectTable = flipud(table(subjectIndices,sites, ...
    'VariableNames',{'SubjectIndex','Site'}));
save(fullfile(batchDirectory,"COMPASS_mooicar_batch_specification.mat"),'Batch');

args = {'TemplateUtilityRoot',root,'SubjectTimecourseDirectory',root, ...
    'ExpectedSubjects',subjectCount};
full = collect_COMPASS_selected_connectivity_heatmap_data(args{:});
rngBefore = rng;
split = collect_COMPASS_selected_connectivity_heatmap_data(args{:},SplitHalf=true);
verifyEqual(testCase,rng,rngBefore);
repeat = collect_COMPASS_selected_connectivity_heatmap_data(args{:},SplitHalf=true);
verifyEqual(testCase,split.SubjectGroups,repeat.SubjectGroups);
verifyEqual(testCase,split.GroupMeanFNCR,full.GroupMeanFNCR);
verifyEqual(testCase,[split.Groups.Subjects],[4 3]);
verifyEqual(testCase,sort(split.SubjectGroups.SubjectIndex),subjectIndices);
verifyEqual(testCase,split.SubjectGroups.Site,sites(split.SubjectGroups.SubjectIndex));
for site = unique(sites)'
    labels = split.SubjectGroups.Group(split.SubjectGroups.Site == site);
    verifyLessThanOrEqual(testCase,abs(nnz(labels == "Half A") - ...
        nnz(labels == "Half B")),1);
end
verify_group_means(testCase,split,full.SubjectFNCZOriginalOrder);

groups = table([7;1;4],["Custom 1";"Custom 2";"Custom 1"], ...
    'VariableNames',{'SubjectIndex','Group'});
custom = collect_COMPASS_selected_connectivity_heatmap_data(args{:}, ...
    SubjectGroups=groups);
verifyEqual(testCase,[custom.Groups.Label],["Custom 1" "Custom 2"]);
verifyEqual(testCase,[custom.Groups.Subjects],[2 1]);
verifyEqual(testCase,custom.SubjectGroups,groups);
verify_group_means(testCase,custom,full.SubjectFNCZOriginalOrder);
end

function verify_group_means(testCase,data,subjectZ)
for group = data.Groups
    rows = data.SubjectGroups.SubjectIndex(data.SubjectGroups.Group == group.Label);
    expectedZ = mean(subjectZ(data.OrderIndex,data.OrderIndex,rows),3);
    verifyEqual(testCase,group.GroupMeanFNCZ,expectedZ,'AbsTol',1e-12);
    verifyEqual(testCase,group.GroupMeanFNCR,tanh(expectedZ),'AbsTol',1e-12);
end
end

function R = coverage_result(name,dims,support)
volume = zeros(dims);
for k = 1:size(support,1)
    volume(support(k,1),support(k,2),support(k,3)) = 10;
end
R = struct();
R.ResultsPrefix = name;
R.ic_data = cat(4,volume,zeros(dims));
R.func_mask = true(dims);
R.ComponentPriorityTable = table((1:2)','VariableNames',{'IC'});
R.FunctionalDomainAssignment.LongTable = table( ...
    1,"Visual","VI",true, ...
    'VariableNames',{'IC','Domain','Abbrev','Included'});
end

function R = agreement_result(name,domains,membership)
R = struct();
R.ResultsPrefix = name;
R.ComponentPriorityTable = table((1:4)','VariableNames',{'IC'});
R.FunctionalDomainAssignment.WideTable = ...
    table((1:4)','VariableNames',{'IC'});
R.FunctionalDomainAssignment.DomainOrder = domains;
R.FunctionalDomainAssignment.IncludedMatrix = membership;
end

function T = agreement_match_table(runA,runB)
n = 4;
T = table(repmat(runA,n,1),(1:n)',repmat(runB,n,1),(1:n)', ...
    [0.9;0.8;0.7;0.2],[0.9;0.8;0.7;0.2], ...
    ["A";"B";"C";"D"],["A";"C";"C";"D"], ...
    [1;2;3;1],[1;3;3;1],[1;2;3;1],[1;2;3;1], ...
    [1;2;1;1],[1;2;1;1], ...
    ["Cortex";"Cortex";"Brainstem";"Cortex"], ...
    ["Cortex";"Cerebellum";"Brainstem";"Cortex"], ...
    'VariableNames',{'RunA','IC_A','RunB','IC_B', ...
    'SignedSpatialCorr','AbsSpatialCorr','PriorityClass_A', ...
    'PriorityClass_B','TissueTier_A','TissueTier_B', ...
    'SpatialTier_A','SpatialTier_B','TemporalTier_A','TemporalTier_B', ...
    'Anatomy_A','Anatomy_B'});
end

function write_component_audit(root,componentCount)
audit = table(repmat("COMPASS_Selected",componentCount,1), ...
    (1:componentCount)',(1:componentCount)',false(componentCount,1), ...
    repmat("A",componentCount,1),repmat("Visual",componentCount,1), ...
    'VariableNames',{'Bank','BankIndex','SourceIC','SignFlipped', ...
    'PriorityClass','ExpandedDomains'});
writetable(audit,fullfile(root,'template_bank_component_audit.csv'));
end

function write_timecourses(root,subject,timecourses)
file = fullfile(root,sprintf( ...
    'BSNIP2_MOOICAR_COMPASS_Selected_sub%d_timecourses_ica_s1_.nii', ...
    subject));
niftiwrite(single(reshape(timecourses, ...
    [size(timecourses,1) 1 1 size(timecourses,2)])),file);
end

function rows = standardize_rows(rows)
rows = (rows-mean(rows,2))./std(rows,0,2);
end

function value = direct_pearson(a,b)
a = a-mean(a);
b = b-mean(b);
value = sum(a.*b)/sqrt(sum(a.^2)*sum(b.^2));
end

function remove_fixture(root)
if isfolder(root)
    rmdir(root,'s');
end
end
