function [Perturbed, Metadata, State] = ...
    apply_COMPASS_tissue_broad_redistribution( ...
    Baseline, Context, Spec, redistributionFraction, State)
%APPLY_COMPASS_TISSUE_BROAD_REDISTRIBUTION Move signal mass to artifact.
%
% The perturbation removes a requested fraction of absolute component mass
% from signal-only voxels and distributes that mass uniformly across the
% non-signal recipient field. Recipient additions follow the
% local baseline sign, so the intervention does not invent arbitrary sign
% reversals.

x = double(Baseline);
if ~isequal(size(x),size(Context.FuncMask))
    error('COMPASS:TissuePerturbationSizeMismatch', ...
        'The baseline map and functional mask have different dimensions.');
end
if ~isscalar(redistributionFraction) || ...
        ~isfinite(redistributionFraction) || ...
        redistributionFraction < 0 || redistributionFraction > 1
    error('COMPASS:InvalidPerturbationDose', ...
        'Tissue redistribution fraction must lie between zero and one.');
end
if any(~isfinite(x(Context.FuncMask)))
    error('COMPASS:InvalidTissueBaseline', ...
        'The baseline map contains nonfinite functional-mask values.');
end

if isempty(fieldnames(State))
    State = prepare_state(x,Context);
end

if redistributionFraction == 0
    Perturbed = x;
    removedMass = 0;
    addedMass = 0;
else
    removal = zeros(size(x));
    removal(State.DonorMask) = redistributionFraction .* ...
        x(State.DonorMask);
    removedMass = sum(abs(removal(State.DonorMask)),'omitnan');

    addition = zeros(size(x));
    addition(State.RecipientMask) = removedMass .* ...
        State.RecipientWeights(State.RecipientMask) .* ...
        State.RecipientSigns(State.RecipientMask);
    addedMass = sum(abs(addition(State.RecipientMask)),'omitnan');

    candidate = x-removal+addition;
    candidate(~Context.FuncMask) = x(~Context.FuncMask);
    Perturbed = restore_centered_l2(candidate,x,Context.FuncMask);
end

Metadata = struct();
Metadata.Type = string(Spec.Name);
Metadata.TissueDose = double(redistributionFraction);
Metadata.TissueDoseLabel = string(Spec.DoseLabel);
Metadata.RequestedSignalMassFraction = double(redistributionFraction);
Metadata.RealizedSignalMassFraction = ...
    removedMass ./ max(State.BaselineDonorMass,eps);
Metadata.BaselineDonorMass = State.BaselineDonorMass;
Metadata.RemovedSignalMass = removedMass;
Metadata.AddedArtifactMass = addedMass;
Metadata.PreNormalizationMassBalanceError = addedMass-removedMass;
Metadata.DonorVoxelCount = nnz(State.DonorMask);
Metadata.RecipientVoxelCount = nnz(State.RecipientMask);
Metadata.DonorMaskMode = "signal-only";
Metadata.RecipientMaskMode = "non-signal";
Metadata.UseProbabilityRecipientWeights = false;
Metadata.PreserveCenteredL2 = true;
Metadata.EvaluationMode = "full";
Metadata.RandomSeed = double(Context.RandomSeed);
end

function State = prepare_state(x,Context)
required = {'FuncMask','SignalMask','ArtifactMask'};
missing = required(~isfield(Context,required));
if ~isempty(missing)
    error('COMPASS:MissingTissuePerturbationContext', ...
        'Missing tissue perturbation context: %s',strjoin(missing,', '));
end

funcMask = logical(Context.FuncMask);
signalMask = logical(Context.SignalMask) & funcMask;
artifactMask = logical(Context.ArtifactMask) & funcMask;
donorMask = signalMask & ~artifactMask;
recipientMask = funcMask & ~signalMask;
if ~any(donorMask,'all')
    error('COMPASS:EmptyTissueDonorMask', ...
        'The signal-only donor mask is empty.');
end
if ~any(recipientMask,'all')
    error('COMPASS:EmptyTissueRecipientMask', ...
        'The non-signal recipient mask is empty.');
end

weights = double(recipientMask);
weights = weights ./ sum(weights,'all');

recipientSigns = sign(x);
dominantSign = sign(sum(x(donorMask),'omitnan'));
if dominantSign == 0 || ~isfinite(dominantSign)
    dominantSign = 1;
end
recipientSigns(recipientMask & recipientSigns == 0) = dominantSign;
recipientSigns(~recipientMask) = 0;

State = struct();
State.DonorMask = donorMask;
State.RecipientMask = recipientMask;
State.RecipientWeights = weights;
State.RecipientSigns = recipientSigns;
State.BaselineDonorMass = sum(abs(x(donorMask)),'omitnan');
if State.BaselineDonorMass <= eps
    error('COMPASS:ZeroTissueDonorMass', ...
        'The signal-only donor region contains zero component mass.');
end
end

function output = restore_centered_l2(candidate,baseline,funcMask)
baselineVoxels = baseline(funcMask);
baselineMean = mean(baselineVoxels,'omitnan');
baselineCentered = baselineVoxels-baselineMean;
targetNorm = norm(baselineCentered,2);

candidateVoxels = candidate(funcMask);
candidateCentered = candidateVoxels-mean(candidateVoxels,'omitnan');
candidateNorm = norm(candidateCentered,2);
if targetNorm <= eps || candidateNorm <= eps
    error('COMPASS:InvalidTissueNormalization', ...
        'Cannot restore centered map magnitude from a zero norm.');
end
output = candidate;
output(funcMask) = baselineMean + ...
    candidateCentered .* (targetNorm/candidateNorm);
end
