function [COMPASS, Out] = run_COMPASS_characterization_suite(COMPASS, opts)
%RUN_COMPASS_CHARACTERIZATION_SUITE Characterize all six current runs.

arguments
    COMPASS (1,1) struct
    opts (1,1) struct = struct()
end
paths=make_COMPASS_analysis_paths();
opts=set_default(opts,'SaveDirectory',paths.Characterization);
opts=set_default(opts,'PrintReport',true);
opts.SaveDirectory=string(opts.SaveDirectory);

reference=make_COMPASS_reference_config();
characterization_options=struct( ...
    'PrintReport',logical(opts.PrintReport), ...
    'ReferenceConfig',reference);
RunCharacterization=characterize_COMPASS_run_matrix( ...
    COMPASS,characterization_options);

domain_options=struct();
domain_options.PrintReport=logical(opts.PrintReport);
domain_options.SaveDirectory=opts.SaveDirectory;
domain_options.AssignmentOptions=reference.Domain;
[COMPASS,DomainCharacterization]= ...
    summarize_COMPASS_expanded_domain_set(COMPASS,domain_options);

Out=struct();
Out.RunCharacterization=RunCharacterization;
Out.DomainCharacterization=DomainCharacterization;
Out.ReferenceConfig=reference;
Out.SaveDirectory=opts.SaveDirectory;

if strlength(opts.SaveDirectory)>0
    if ~isfolder(opts.SaveDirectory),mkdir(opts.SaveDirectory);end
    save(fullfile(opts.SaveDirectory,'COMPASS_characterization.mat'), ...
        'Out','-v7.3');
    writetable(RunCharacterization.RunSummary,fullfile( ...
        opts.SaveDirectory,'run_summary.csv'));
    writetable(RunCharacterization.TierDistribution,fullfile( ...
        opts.SaveDirectory,'priority_tier_distribution.csv'));
    writetable(RunCharacterization.IssueDistribution,fullfile( ...
        opts.SaveDirectory,'issue_distribution.csv'));
    writetable(RunCharacterization.SpatialSummary,fullfile( ...
        opts.SaveDirectory,'spatial_summary.csv'));
    issue_runs=fieldnames(RunCharacterization.ComponentIssues);
    for k=1:numel(issue_runs)
        writetable(RunCharacterization.ComponentIssues.(issue_runs{k}), ...
            fullfile(opts.SaveDirectory, ...
            "component_issues_"+string(issue_runs{k})+".csv"));
    end
end
end

function S=set_default(S,name,value)
if ~isfield(S,name)||isempty(S.(name)),S.(name)=value;end
end
