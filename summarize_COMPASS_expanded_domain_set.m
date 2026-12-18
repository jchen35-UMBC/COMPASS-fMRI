function [Results, Summary] = summarize_COMPASS_expanded_domain_set(Results, opts)
%SUMMARIZE_COMPASS_EXPANDED_DOMAIN_SET Summarize the reported analysis set.
%   Assigns the seven functional domains using the reference energy-or-
%   activation rule and summarizes the expanded set used throughout the
%   manuscript. No alternative analysis-set modes are evaluated.

arguments
    Results (1,1) struct
    opts (1,1) struct = struct()
end

opts = set_default(opts,'PrintReport',true);
opts = set_default(opts,'SaveDirectory',"");
opts = set_default(opts,'RunOrder', { ...
    'GSP_ERBM','GSP_InfoMax','BSNIP2_ERBM','BSNIP2_InfoMax', ...
    'HCP_ERBM','HCP_InfoMax'});
opts = set_default(opts,'AssignmentOptions',struct());
opts.SaveDirectory = string(opts.SaveDirectory);

runKeys = ordered_run_keys(Results,opts.RunOrder);
if isempty(runKeys)
    error('COMPASS:MissingRuns','Results contains no COMPASS runs.');
end

firstRun = Results.(runKeys{1});
domainCount = numel(firstRun.AnatomicalEval.AllenDomains.Labels);
runRows = cell(numel(runKeys),7);
domainRows = cell(numel(runKeys)*domainCount,12);
domainRow = 0;

for r = 1:numel(runKeys)
    key = runKeys{r};
    R = Results.(key);
    assignOpts = opts.AssignmentOptions;
    assignOpts.verbose = false;
    assignOpts.attachToComponentPriorityTable = true;
    [R,A] = assign_COMPASS_functional_domains(R,assignOpts);
    Results.(key) = R;

    T = A.LongTable;
    keep = logical(T.Included);
    selectedICs = unique(double(T.IC(keep)));
    multiplicity = membership_multiplicity(double(T.IC(keep)));
    prefix = get_text(R,'ResultsPrefix',string(key));
    dataset = get_text(R,'Dataset',extractBefore(prefix,"_"));
    algorithm = get_text(R,'Algorithm',extractAfter(prefix,"_"));

    runRows(r,:) = {dataset,algorithm,prefix,height(R.ComponentPriorityTable), ...
        numel(selectedICs),sum(keep),sum(multiplicity > 1)};

    for d = 1:numel(A.DomainOrder)
        domain = string(A.DomainOrder(d));
        abbreviation = string(A.DomainAbbrev(d));
        selected = keep & T.Domain == domain;
        priority = string(T.PriorityClass(selected));
        ids = unique(double(T.IC(selected)));
        domainRow = domainRow + 1;
        domainRows(domainRow,:) = {dataset,algorithm,prefix,domain,abbreviation, ...
            sum(startsWith(priority,"A")),sum(startsWith(priority,"B")), ...
            sum(startsWith(priority,"C")),sum(startsWith(priority,"D")), ...
            sum(selected),numel(ids),join_ids(ids)};
    end
end

Summary = struct();
Summary.Options = opts;
Summary.Definitions = definition_table(opts.AssignmentOptions);
Summary.RunSummary = cell2table(runRows,'VariableNames', { ...
    'Dataset','Algorithm','ResultsPrefix','NumComponents', ...
    'UniqueAssignedComponents','DomainMembershipRows','MultiDomainComponents'});
Summary.TierCounts = cell2table(domainRows,'VariableNames', { ...
    'Dataset','Algorithm','ResultsPrefix','Domain','Abbrev', ...
    'A','B','C','D','TotalMemberships','UniqueComponents','ComponentIDs'});
Summary.PresentationCounts = make_presentation_table( ...
    Summary.TierCounts,runKeys,Results);

if opts.PrintReport
    fprintf('\nCOMPASS EXPANDED FUNCTIONAL-DOMAIN SET\n');
    fprintf('============================================================\n');
    disp(Summary.RunSummary);
    disp(Summary.TierCounts(:,{ ...
        'ResultsPrefix','Domain','A','B','C','D','TotalMemberships','ComponentIDs'}));
end

if strlength(opts.SaveDirectory) > 0
    outputDirectory = char(opts.SaveDirectory);
    if ~isfolder(outputDirectory), mkdir(outputDirectory); end
    save(fullfile(outputDirectory,'COMPASS_expanded_domain_summary.mat'),'Summary');
    writetable(Summary.Definitions,fullfile(outputDirectory,'expanded_domain_definitions.csv'));
    writetable(Summary.RunSummary,fullfile(outputDirectory,'expanded_domain_run_summary.csv'));
    writetable(Summary.TierCounts,fullfile(outputDirectory,'expanded_domain_counts.csv'));
end
end

function opts = set_default(opts,name,value)
if ~isfield(opts,name) || isempty(opts.(name)), opts.(name) = value; end
end

function keys = ordered_run_keys(Results,requestedOrder)
allKeys = fieldnames(Results);
keys = cell(0,1);
for k = 1:numel(requestedOrder)
    key = char(string(requestedOrder{k}));
    if isfield(Results,key), keys{end+1,1} = key; end %#ok<AGROW>
end
keys = [keys;setdiff(allKeys,keys,'stable')];
end

function counts = membership_multiplicity(ids)
if isempty(ids), counts = zeros(0,1); return; end
[~,~,group] = unique(ids);
counts = accumarray(group,1);
end

function value = get_text(S,name,fallback)
if isfield(S,name) && ~isempty(S.(name)) && strlength(string(S.(name))) > 0
    value = string(S.(name));
else
    value = string(fallback);
end
end

function value = join_ids(ids)
if isempty(ids), value = ""; else, value = strjoin(string(ids(:).'),","); end
end

function D = definition_table(options)
reference = make_COMPASS_reference_config();
policy = reference.Domain;
names = fieldnames(options);
for k = 1:numel(names), policy.(names{k}) = options.(names{k}); end
Rule = ["Domain membership";"Expanded-set eligibility"];
Definition = [ ...
    sprintf("Dominant energy or activation overlap reaches %.2f.", ...
        policy.expandedMinDomainCoverage); ...
    sprintf("Classes A/B are retained; eligible C/D components require all tiers <= %d, ventricular energy < %.2f, and no hard anatomical flag; D must agree with its special domain.", ...
        policy.maxAllowedTier,policy.maxVentricleEnergy)];
D = table(Rule,Definition);
end

function P = make_presentation_table(T,runKeys,Results)
[~,firstRows] = unique(T.Domain,'stable');
domainOrder = T.Domain(sort(firstRows));
abbreviation = strings(numel(domainOrder),1);
values = zeros(numel(domainOrder),numel(runKeys));
variableNames = cell(1,numel(runKeys));
for r = 1:numel(runKeys)
    key = runKeys{r};
    prefix = get_text(Results.(key),'ResultsPrefix',string(key));
    variableNames{r} = matlab.lang.makeValidName(char(prefix));
    for d = 1:numel(domainOrder)
        rows = T.ResultsPrefix == prefix & T.Domain == domainOrder(d);
        values(d,r) = sum(T.TotalMemberships(rows));
        if any(rows), abbreviation(d) = T.Abbrev(find(rows,1)); end
    end
end
P = table(domainOrder,abbreviation,'VariableNames',{'Domain','Abbrev'});
P = [P,array2table(values,'VariableNames',variableNames)];
end
