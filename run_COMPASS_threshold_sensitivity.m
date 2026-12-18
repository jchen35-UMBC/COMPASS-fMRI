function Out = run_COMPASS_threshold_sensitivity(COMPASS, opts)
%RUN_COMPASS_THRESHOLD_SENSITIVITY Prespecified robustness analysis.
% A current-schema in-memory consistency check is mandatory. Fast variants
% reclassify saved features; z-threshold variants use full pipeline reruns.

arguments
    COMPASS (1,1) struct
    opts (1,1) struct = struct()
end
opts=option_defaults(opts,struct('RunFullZVariants',false, ...
    'PrintReport',true, ...
    'PrintTransitionDetails',false,'SaveDirectory',""));
opts.SaveDirectory=string(opts.SaveDirectory);

reference_reclassified = struct();
runs = string(fieldnames(COMPASS));
for run_name=runs'
    reference_reclassified.(run_name) = reclassify_COMPASS_result( ...
        COMPASS.(run_name),struct());
end
Equivalence = assert_loaded_reference_consistency( ...
    COMPASS,reference_reclassified,opts.PrintReport);

Variants = build_COMPASS_sensitivity_configurations();
if ~opts.RunFullZVariants
    Variants = Variants([Variants.ExecutionMode]~="full");
end

metric_rows=cell(0,15); transition_rows=cell(0,8); domain_rows=cell(0,6);
component_transition_parts=cell(0,1); component_transition_part=0;
reference_classes=struct(); reference_ids=struct();
reference_domains=struct();

for v=1:numel(Variants)
    V=Variants(v);
    if V.ExecutionMode=="full"
        run_opts=struct('ForceOverwrite',true,'ContinueOnError',false, ...
            'SaveResult',false,'WriteStatusFile',false, ...
            'GenerateAlignmentOverlay',false,'COMPASSConfig',V.Config);
        [variant_results,status]=run_COMPASS_all(run_opts); %#ok<ASGLU>
        for run_name=string(fieldnames(variant_results))'
            domain_opts=V.Config.Domain;
            [variant_results.(run_name),~]=assign_COMPASS_functional_domains( ...
                variant_results.(run_name),domain_opts);
        end
    else
        variant_results=struct();
        for run_name=runs'
            variant_results.(run_name)=reclassify_COMPASS_result( ...
                COMPASS.(run_name),V.Config);
        end
    end

    for run_name=runs'
        R=variant_results.(run_name); T=sortrows(R.ComponentPriorityTable,'IC');
        ids=double(T.IC(:));
        letters=class_letter(T.PriorityClass);
        counts=arrayfun(@(x)sum(letters==x),["A","B","C","D","E"]);
        D=R.FunctionalDomainAssignment;
        unique_retained=sum(D.WideTable.DomainKeepAny);
        multidomain=sum(D.WideTable.NumIncludedDomains>1);
        metric_rows(end+1,:)={V.Name,V.Description,V.ExecutionMode,run_name, ...
            height(T),counts(1),counts(2),counts(3),counts(4),counts(5), ...
            sum(T.TissueTier==4),sum(T.SpatialTier==4),sum(T.TemporalTier==4), ...
            unique_retained,multidomain}; %#ok<AGROW>

        if V.Name=="reference"
            reference_classes.(run_name)=letters;
            reference_ids.(run_name)=ids;
            reference_domains.(run_name)=D;
        else
            ref=reference_classes.(run_name);
            ref_ids=reference_ids.(run_name);
            if ~isequal(ids,ref_ids)
                error('COMPASS:ThresholdSensitivityICAlignment', ...
                    ['Component IDs do not align for run %s under ' ...
                    'sensitivity variant %s.'],run_name,V.Name);
            end

            ref_ab=ismember(ref,["A","B"]);
            variant_ab=ismember(letters,["A","B"]);
            changed=letters~=ref;
            ab_status=repmat("OutsideAB",height(T),1);
            ab_status(ref_ab & variant_ab)="RetainedAB";
            ab_status(ref_ab & ~variant_ab)="LostAB";
            ab_status(~ref_ab & variant_ab)="GainedAB";

            component_transition_part=component_transition_part+1;
            component_transition_parts{component_transition_part,1}=table( ...
                repmat(V.Name,height(T),1), ...
                repmat(V.Description,height(T),1), ...
                repmat(V.ExecutionMode,height(T),1), ...
                repmat(run_name,height(T),1),ids,ref,letters,changed, ...
                ref_ab,variant_ab,ab_status,ref+"->"+letters, ...
                'VariableNames',{'Variant','Description','ExecutionMode', ...
                'Run','IC','ReferenceClass','VariantClass','Changed', ...
                'ReferenceAB','VariantAB','ABStatus','Transition'});

            transition_rows(end+1,:)={V.Name,run_name,sum(letters~=ref), ...
                mean(letters==ref), ...
                sum((ref=="A"|ref=="B") & ~(letters=="A"|letters=="B")), ...
                sum(~(ref=="A"|ref=="B") & (letters=="A"|letters=="B")), ...
                sum(letters=="A"|letters=="B"),height(T)}; %#ok<AGROW>
            domain_rows=[domain_rows; domain_stability_rows(V.Name,run_name, ...
                reference_domains.(run_name),D)]; %#ok<AGROW>
        end
    end
end

Metrics=cell2table(metric_rows,'VariableNames',{'Variant','Description','ExecutionMode', ...
    'Run','N','A','B','C','D','E','TissueTier4','SpatialTier4','TemporalTier4', ...
    'ExpandedUniqueComponents','ExpandedMultidomainComponents'});
Transitions=cell2table(transition_rows,'VariableNames',{'Variant','Run','ChangedClassCount', ...
    'ClassAgreementRate','ReferenceABLost','NewABGained','ABCount','N'});
DomainStability=cell2table(domain_rows,'VariableNames',{'Variant','Run','Domain', ...
    'ReferenceCount','VariantCount','CountChange'});
ComponentTransitions=vertcat(component_transition_parts{:});
TransitionCounts=transition_count_table(ComponentTransitions);
TransitionSummary=transition_summary_table(ComponentTransitions);
assert_transition_consistency(ComponentTransitions,Transitions,TransitionCounts);

Out=struct('ReferenceEquivalence',Equivalence,'Variants',Variants,'Metrics',Metrics, ...
    'Transitions',Transitions,'ComponentTransitions',ComponentTransitions, ...
    'TransitionCounts',TransitionCounts,'TransitionSummary',TransitionSummary, ...
    'DomainStability',DomainStability,'Options',opts);

if opts.PrintReport
    fprintf('\nCOMPASS THRESHOLD-SENSITIVITY ANALYSIS\n');
    disp(Metrics(:,{'Variant','Run','A','B','C','D','E','ExpandedUniqueComponents'}));
    fprintf('\nClass transitions relative to reference:\n'); disp(Transitions);
    if opts.PrintTransitionDetails
        fprintf('\nDominant class-transition directions relative to reference:\n');
        disp(TransitionSummary(:,{'Variant','Run','ChangedClassCount', ...
            'TopTransition1','TopTransition1Count', ...
            'TopTransition2','TopTransition2Count'}));
    end
    fprintf('\nFunctional-domain membership stability relative to reference:\n'); disp(DomainStability);
end
if strlength(opts.SaveDirectory)>0
    if ~isfolder(opts.SaveDirectory),mkdir(opts.SaveDirectory);end
    save(fullfile(opts.SaveDirectory,'COMPASS_threshold_sensitivity.mat'),'Out','-v7.3');
    writetable(Metrics,fullfile(opts.SaveDirectory,'threshold_sensitivity_metrics.csv'));
    writetable(Transitions,fullfile(opts.SaveDirectory,'threshold_sensitivity_transitions.csv'));
    writetable(ComponentTransitions,fullfile(opts.SaveDirectory, ...
        'threshold_sensitivity_component_transitions.csv'));
    writetable(TransitionCounts,fullfile(opts.SaveDirectory, ...
        'threshold_sensitivity_transition_counts.csv'));
    writetable(TransitionSummary,fullfile(opts.SaveDirectory, ...
        'threshold_sensitivity_transition_summary.csv'));
    writetable(DomainStability,fullfile(opts.SaveDirectory,'threshold_sensitivity_domains.csv'));
end
end

function Counts=transition_count_table(C)
[group,variant,run_name,reference_class,variant_class,transition,changed]= ...
    findgroups(C.Variant,C.Run,C.ReferenceClass,C.VariantClass, ...
    C.Transition,C.Changed);
count=splitapply(@numel,C.IC,group);
Counts=table(variant,run_name,reference_class,variant_class,transition, ...
    changed,count,'VariableNames',{'Variant','Run','ReferenceClass', ...
    'VariantClass','Transition','Changed','Count'});
Counts=sortrows(Counts,{'Variant','Run','ReferenceClass','VariantClass'});
end

function Summary=transition_summary_table(C)
pairs=unique(C(:,{'Variant','Description','ExecutionMode','Run'}), ...
    'rows','stable');
rows=cell(height(pairs),10);
for k=1:height(pairs)
    selected=C.Variant==pairs.Variant(k) & C.Run==pairs.Run(k);
    changed_rows=C(selected & C.Changed,:);
    labels=sort(unique(changed_rows.Transition));
    counts=zeros(numel(labels),1);
    for j=1:numel(labels)
        counts(j)=sum(changed_rows.Transition==labels(j));
    end
    [counts,order]=sort(counts,'descend');
    labels=labels(order);

    top1=""; top1_count=0; top2=""; top2_count=0;
    breakdown="None";
    if ~isempty(labels)
        top1=labels(1); top1_count=counts(1);
        if numel(labels)>=2
            top2=labels(2); top2_count=counts(2);
        end
        breakdown=strjoin(labels+": "+string(counts),"; ");
    end

    rows(k,:)={pairs.Variant(k),pairs.Description(k), ...
        pairs.ExecutionMode(k),pairs.Run(k),height(changed_rows), ...
        top1,top1_count,top2,top2_count,breakdown};
end
Summary=cell2table(rows,'VariableNames',{'Variant','Description', ...
    'ExecutionMode','Run','ChangedClassCount','TopTransition1', ...
    'TopTransition1Count','TopTransition2','TopTransition2Count', ...
    'TransitionBreakdown'});
end

function assert_transition_consistency(C,Transitions,Counts)
for k=1:height(Transitions)
    variant=string(Transitions.Variant(k));
    run_name=string(Transitions.Run(k));
    selected=C.Variant==variant & C.Run==run_name;
    current=C(selected,:);
    count_selected=Counts.Variant==variant & Counts.Run==run_name;

    checks=[ ...
        height(current)==Transitions.N(k), ...
        sum(current.Changed)==Transitions.ChangedClassCount(k), ...
        sum(current.ReferenceAB & ~current.VariantAB)==Transitions.ReferenceABLost(k), ...
        sum(~current.ReferenceAB & current.VariantAB)==Transitions.NewABGained(k), ...
        sum(Counts.Count(count_selected))==Transitions.N(k)];
    if ~all(checks)
        error('COMPASS:ThresholdTransitionAuditMismatch', ...
            ['Detailed transition audit does not reproduce the existing ' ...
            'summary for variant %s, run %s.'],variant,run_name);
    end
end
end

function rows=domain_stability_rows(variant,run_name,A,B)
domains=string(A.DomainSummary.Domain); rows=cell(0,6);
for domain=domains'
    a=A.LongTable.IC(A.LongTable.Domain==domain & A.LongTable.Included);
    b=B.LongTable.IC(B.LongTable.Domain==domain & B.LongTable.Included);
    rows(end+1,:)={variant,run_name,domain,numel(a),numel(b), ...
        numel(b)-numel(a)}; %#ok<AGROW>
end
end

function letters=class_letter(classes)
classes=upper(strtrim(string(classes))); letters=extractBefore(classes+"_",2);
letters(~ismember(letters,["A","B","C","D","E"]))="";
end

function Report=assert_loaded_reference_consistency(Original,Reclassified,print_report)
reference=make_COMPASS_reference_config();
runs=string(fieldnames(Original));
rows=cell(numel(runs),4);
priority_fields=["IC","TissueTier","SpatialTier","TemporalTier", ...
    "PriorityClass","HardFlagCount","MildConcernCount"];

for k=1:numel(runs)
    run_name=runs(k);
    run_key=char(run_name);
    if ~isfield(Reclassified,run_key)
        error('COMPASS:MissingReferenceRun', ...
            'Reference reclassification is missing run %s.',run_name);
    end
    current=Original.(run_key);
    rebuilt=Reclassified.(run_key);
    saved_schema=get_saved_schema(current);
    if saved_schema~=string(reference.SchemaVersion)
        error('COMPASS:OutdatedSensitivityBaseline', ...
            ['%s uses %s, but threshold sensitivity requires %s. ' ...
             'Run Driver section 1 first.'], ...
            run_name,saved_schema,reference.SchemaVersion);
    end

    current_priority=sortrows(current.ComponentPriorityTable,'IC');
    rebuilt_priority=sortrows(rebuilt.ComponentPriorityTable,'IC');
    priority_pass=same_table_fields( ...
        current_priority,rebuilt_priority,priority_fields);

    domain_pass=true;
    if isfield(current,'FunctionalDomainAssignment')
        current_domain=sortrows( ...
            current.FunctionalDomainAssignment.LongTable,{'IC','Domain'});
        rebuilt_domain=sortrows( ...
            rebuilt.FunctionalDomainAssignment.LongTable,{'IC','Domain'});
        domain_fields=["IC","Domain","DomainPass","Included"];
        domain_pass=same_table_fields( ...
            current_domain,rebuilt_domain,domain_fields);
    end
    rows(k,:)={run_name,saved_schema,priority_pass,domain_pass};
end

Summary=cell2table(rows,'VariableNames', ...
    {'Run','Schema','PriorityOutcomePass','DomainMembershipPass'});
Report=struct();
Report.Mode="current-schema in-memory consistency";
Report.Summary=Summary;
Report.Pass=all(Summary.PriorityOutcomePass & Summary.DomainMembershipPass);
if print_report
    fprintf('\nCOMPASS CURRENT-REFERENCE CONSISTENCY CHECK\n');
    disp(Summary);
    fprintf('Overall result: %s\n',string_pass(Report.Pass));
end
if ~Report.Pass
    error('COMPASS:CurrentReferenceConsistencyFailed', ...
        ['Reference reclassification does not reproduce the loaded current-', ...
         'schema priority/domain outcomes.']);
end
end

function version=get_saved_schema(R)
version="missing schema";
if isfield(R,'COMPASSConfigSchemaVersion') && ...
        strlength(string(R.COMPASSConfigSchemaVersion))>0
    version=string(R.COMPASSConfigSchemaVersion);
elseif isfield(R,'COMPASSConfig') && isstruct(R.COMPASSConfig) && ...
        isfield(R.COMPASSConfig,'SchemaVersion')
    version=string(R.COMPASSConfig.SchemaVersion);
end
end

function pass=same_table_fields(A,B,fields)
missing=setdiff(fields,intersect(string(A.Properties.VariableNames), ...
    string(B.Properties.VariableNames)));
if ~isempty(missing) || height(A)~=height(B)
    pass=false;
    return
end
pass=true;
for field=fields
    a=A.(field);
    b=B.(field);
    if isnumeric(a) || islogical(a)
        equal=isequaln(a,b);
    else
        equal=isequaln(string(a),string(b));
    end
    if ~equal
        pass=false;
        return
    end
end
end

function value=string_pass(pass)
if pass,value="PASS";else,value="FAIL";end
end

function opts=option_defaults(opts,defaults)
names=fieldnames(defaults);
for k=1:numel(names)
    if ~isfield(opts,names{k})||isempty(opts.(names{k})),opts.(names{k})=defaults.(names{k});end
end
end
