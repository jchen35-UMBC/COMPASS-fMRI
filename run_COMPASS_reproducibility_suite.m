function [COMPASS, Out] = run_COMPASS_reproducibility_suite(COMPASS, opts)
%RUN_COMPASS_REPRODUCIBILITY_SUITE Run the final reproducibility analyses.

arguments
    COMPASS (1,1) struct
    opts (1,1) struct = struct()
end
environment=make_COMPASS_environment();
opts=set_default(opts,'Environment',environment);
environment=opts.Environment;
paths=make_COMPASS_analysis_paths(environment.OutputRoot);
opts=set_default(opts,'Paths',paths);
opts=set_default(opts,'PrintReport',true);
P=opts.Paths;
reference=make_COMPASS_reference_config();

% Ensure the contextual expanded-domain assignments needed by agreement
% analyses are attached to every in-memory run.
run_names=string(fieldnames(COMPASS));
domain_options=reference.Domain;
domain_options.verbose=false;
for run_name=run_names'
    run_key=char(run_name);
    [COMPASS.(run_key),~]=assign_COMPASS_functional_domains( ...
        COMPASS.(run_key),domain_options);
end

spatial_options=struct();
spatial_options.MatchThreshold=0.40;
spatial_options.AllowGreedyFallback=false;
spatial_options.PrintReport=logical(opts.PrintReport);
spatial_options.SaveDirectory=P.SpatialReproducibility;
Spatial=run_COMPASS_cross_run_reproducibility( ...
    COMPASS,spatial_options);

coverage_options=struct();
coverage_options.ZThreshold=1.96;
coverage_options.AutoAssignDomains=true;
coverage_options.PrintReport=logical(opts.PrintReport);
coverage_options.SaveDirectory=P.DomainCoverage;
coverage_options.AssignmentOptions=reference.Domain;
DomainCoverage=run_COMPASS_domain_coverage_reproducibility( ...
    COMPASS,coverage_options);

neuromark_options=struct();
neuromark_options.NeuromarkNiftiFile=environment.NeuromarkNifti;
neuromark_options.MembershipFile=environment.NeuromarkMembership;
neuromark_options.GridReferenceFile=environment.NeuromarkGridReference;
neuromark_options.ZThreshold=1.96;
neuromark_options.AutoAssignDomains=true;
neuromark_options.PrintReport=logical(opts.PrintReport);
neuromark_options.SaveDirectory=P.NeuromarkCoverage;
neuromark_options.AssignmentOptions=reference.Domain;
NeuromarkCoverage=run_COMPASS_Neuromark_domain_coverage( ...
    COMPASS,neuromark_options);

agreement_options=struct();
agreement_options.ComponentSet="all";
agreement_options.MaskMode="six-run-intersection";
agreement_options.MatchThreshold=0.40;
agreement_options.PrintReport=logical(opts.PrintReport);
agreement_options.SaveDirectory=P.MatchedAgreement;
MatchedAgreement=run_COMPASS_matched_characterization_agreement( ...
    COMPASS,Spatial,agreement_options);

Out=struct();
Out.Spatial=Spatial;
Out.DomainCoverage=DomainCoverage;
Out.NeuromarkCoverage=NeuromarkCoverage;
Out.MatchedAgreement=MatchedAgreement;
Out.Paths=P;
if ~isfolder(P.Reproducibility),mkdir(P.Reproducibility);end
save(fullfile(P.Reproducibility,'COMPASS_reproducibility_suite.mat'), ...
    'Out','-v7.3');
end

function S=set_default(S,name,value)
if ~isfield(S,name)||isempty(S.(name)),S.(name)=value;end
end
