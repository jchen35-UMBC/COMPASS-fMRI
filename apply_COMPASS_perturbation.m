function [Perturbed, Metadata, State] = apply_COMPASS_perturbation( ...
    Baseline, Context, Spec, Dose, State)
%APPLY_COMPASS_PERTURBATION Dispatch one controlled perturbation.
%
% New perturbation families should implement the same return contract and
% add one case here.  ChangedData tells the evaluator which COMPASS modules
% must be recomputed.

if nargin < 5
    State = struct();
end

name = string(Spec.Name);
switch name
    case "spatial.gaussian_fragmentation_redistribution"
        [Perturbed, Metadata, State] = ...
            apply_COMPASS_spatial_gaussian_fragmentation( ...
            Baseline, Context, Spec, Dose, State);
        Metadata.ChangedData = "spatial";

    case "temporal.additive_outlier"
        [Perturbed, Metadata, State] = ...
            apply_COMPASS_temporal_additive_outliers( ...
            Baseline, Context, Spec, Dose, State);
        Metadata.ChangedData = "temporal";

    case "tissue.broad_nonsignal_redistribution"
        [Perturbed, Metadata, State] = ...
            apply_COMPASS_tissue_broad_redistribution( ...
            Baseline, Context, Spec, Dose, State);
        Metadata.ChangedData = "tissue";

    otherwise
        error('COMPASS:UnknownPerturbation', ...
            'Unknown perturbation type: %s', name);
end
end
