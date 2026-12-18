function [yPerturbed, Metadata, State] = ...
    apply_COMPASS_temporal_additive_outliers( ...
    y, Context, Spec, amplitudeSD, State)
%APPLY_COMPASS_TEMPORAL_ADDITIVE_OUTLIERS Add classical additive outliers.

y = double(y(:));
if ~isscalar(amplitudeSD) || ~isfinite(amplitudeSD) || amplitudeSD < 0
    error('COMPASS:InvalidPerturbationDose', ...
        'Temporal amplitude must be a finite nonnegative scalar.');
end

if isempty(fieldnames(State))
    State = prepare_outlier_state(y, Context, Spec);
end

sigmaY = std(y, 0, 'omitnan');
if ~isfinite(sigmaY) || sigmaY <= eps
    error('COMPASS:InvalidTemporalBaseline', ...
        'Temporal component has zero or invalid standard deviation.');
end

if amplitudeSD == 0
    yPerturbed = y;
else
    pattern = zeros(size(y));
    pattern(State.SpikeIndices) = State.SpikeSigns;
    yPerturbed = y + amplitudeSD .* sigmaY .* pattern;
end

Metadata = struct();
Metadata.Type = string(Spec.Name);
Metadata.RequestedAmplitudeSD = double(amplitudeSD);
Metadata.SpikeFraction = numel(State.SpikeIndices) / numel(y);
Metadata.NumSpikes = numel(State.SpikeIndices);
Metadata.SpikeIndices = State.SpikeIndices;
Metadata.SpikeSigns = State.SpikeSigns;
Metadata.SpikeSignMode = State.SignMode;
Metadata.BaselineTemporalSD = sigmaY;
Metadata.RandomSeed = double(Context.RandomSeed);
end

function State = prepare_outlier_state(y, Context, Spec)
nTimepoints = numel(y);
nSpikes = max(1, round(double(Spec.SpikeFraction) * nTimepoints));
minimumSeparation = max(1, round(double(Spec.MinimumSpikeSeparation)));

% Avoid endpoints because a spike at an endpoint contributes only one
% temporal derivative, whereas an interior spike contributes two.
if nTimepoints >= 3
    candidates = (2:(nTimepoints-1))';
else
    candidates = (1:nTimepoints)';
end

oldRng = rng;
rngCleanup = onCleanup(@() rng(oldRng));
rng(double(Context.RandomSeed), 'twister');
candidates = candidates(randperm(numel(candidates)));

indices = zeros(nSpikes,1);
nChosen = 0;
for k = 1:numel(candidates)
    candidate = candidates(k);
    if nChosen > 0 && ...
            any(abs(indices(1:nChosen)-candidate) < minimumSeparation)
        continue
    end
    nChosen = nChosen + 1;
    indices(nChosen) = candidate;
    if nChosen == nSpikes
        break
    end
end

if nChosen < nSpikes
    error('COMPASS:InsufficientSpikeLocations', ...
        ['Could place only %d of %d temporal outliers with minimum ', ...
         'separation %d.'], nChosen, nSpikes, minimumSeparation);
end
indices = sort(indices);

baselineMedian = median(y,'omitnan');
signs = sign(y(indices)-baselineMedian);

% Exact median ties have no outward direction. Resolve only those ties
% reproducibly, with approximately balanced signs.
tied = signs == 0 | ~isfinite(signs);
nTied = nnz(tied);
if nTied > 0
    centered = y-baselineMedian;
    orientation = sign(sum(centered.^3,'omitnan'));
    if orientation == 0 || ~isfinite(orientation)
        firstNonzero = find(isfinite(centered) & centered ~= 0,1);
        if isempty(firstNonzero)
            orientation = 1;
        else
            orientation = sign(centered(firstNonzero));
        end
    end
    tieSigns = ones(nTied,1);
    tieSigns(1:floor(nTied/2)) = -1;
    tieSigns = tieSigns(randperm(nTied));
    signs(tied) = orientation .* tieSigns;
end

State = struct();
State.SpikeIndices = indices;
State.SpikeSigns = signs;
State.SignMode = "away-from-median";
clear rngCleanup;
end
