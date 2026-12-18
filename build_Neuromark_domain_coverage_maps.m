function Coverage = build_Neuromark_domain_coverage_maps( ...
    Reference,analysisMask,opts)
%BUILD_NEUROMARK_DOMAIN_COVERAGE_MAPS Build seven NeuroMark domain maps.
%
% The supplied NeuroMark membership table is used directly. This wrapper
% adapts the reference to build_COMPASS_domain_coverage_maps so the
% NeuroMark and COMPASS components receive exactly the same within-mask
% z-scoring, activity threshold, and domain merge implementation.

arguments
    Reference (1,1) struct
    analysisMask
    opts (1,1) struct = struct()
end

required = {'Name','ic_data','IntrinsicSupportAny','MembershipTable', ...
    'NumComponents','DomainOrder','DomainAbbrev'};
for k = 1:numel(required)
    if ~isfield(Reference,required{k})
        error('COMPASS:InvalidNeuromarkReference', ...
            'NeuroMark reference is missing field %s.',required{k});
    end
end
if size(Reference.ic_data,4) ~= Reference.NumComponents
    error('COMPASS:NeuromarkComponentDimension', ...
        'NeuroMark components must occupy NIfTI dimension 4.');
end

R = struct();
R.ResultsPrefix = Reference.Name;
R.ic_data = Reference.ic_data;
R.func_mask = Reference.IntrinsicSupportAny;
R.ComponentPriorityTable = table((1:Reference.NumComponents)', ...
    'VariableNames',{'IC'});
R.FunctionalDomainAssignment = struct();
R.FunctionalDomainAssignment.LongTable = Reference.MembershipTable;
R.FunctionalDomainAssignment.LongTable.Included = logical( ...
    R.FunctionalDomainAssignment.LongTable.NeuromarkMember);

opts.DomainOrder = Reference.DomainOrder;
opts.DomainAbbrev = Reference.DomainAbbrev;

Coverage = build_COMPASS_domain_coverage_maps(R,analysisMask,opts);
Coverage.ReferenceType = "Neuromark";
Coverage.ReferenceMembershipTable = Reference.MembershipTable;
Coverage.ComponentDimension = 4;
end
