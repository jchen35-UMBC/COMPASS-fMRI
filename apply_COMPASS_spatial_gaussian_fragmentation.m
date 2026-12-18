function [xPerturbed, Metadata, State] = ...
    apply_COMPASS_spatial_gaussian_fragmentation( ...
    x, Context, Spec, rho, State)
%APPLY_COMPASS_SPATIAL_GAUSSIAN_FRAGMENTATION Perturb cortical-GM morphology.
%
% The perturbation is constructed once per component/replicate and reused
% at every dose. A requested fraction of top-two core energy is moved into
% the Gaussian pattern, after which the baseline functional-mask mean and
% centered L2 energy are restored.

x = double(x);
funcMask = logical(Context.FuncMask);

if ~isequal(size(x), size(funcMask))
    error('COMPASS:PerturbationSizeMismatch', ...
        'Spatial component and functional mask dimensions differ.');
end
if ~isscalar(rho) || ~isfinite(rho) || rho < 0 || rho > 1
    error('COMPASS:InvalidPerturbationDose', ...
        'Spatial redistribution must be a finite scalar from zero to one.');
end

if isempty(fieldnames(State))
    State = prepare_fragmentation_state(x, Context, Spec);
end

xCentered = zeros(size(x));
xCentered(funcMask) = x(funcMask) - mean(x(funcMask), 'omitnan');
xNorm = norm(xCentered(funcMask), 2);
qNorm = norm(State.Pattern(funcMask), 2);
coreNorm = norm(State.CoreMap(funcMask),2);
if xNorm <= eps || qNorm <= eps
    error('COMPASS:InvalidSpatialPerturbation', ...
        'Baseline component or Gaussian perturbation has zero norm.');
end
if coreNorm <= eps
    error('COMPASS:InvalidSpatialCore', ...
        'The baseline top-two suprathreshold core has zero norm.');
end

sourceCoreEnergyFraction = coreNorm^2 / xNorm^2;

if rho == 0
    xPerturbed = x;
    realizedRho = 0;
    realizedGlobalRho = 0;
else
    fragment = State.Pattern .* (coreNorm / qNorm);
    residual = x - State.CoreMap;
    candidate = residual + sqrt(1-rho).*State.CoreMap + ...
        sqrt(rho).*fragment;
    xPerturbed = restore_centered_energy(candidate,x,funcMask);
    realizedRho = norm( ...
        sqrt(rho).*fragment(funcMask),2)^2 / coreNorm^2;
    realizedGlobalRho = norm( ...
        sqrt(rho).*fragment(funcMask),2)^2 / xNorm^2;
end

Metadata = struct();
Metadata.Type = string(Spec.Name);
Metadata.SpatialDose = double(rho);
Metadata.SpatialDoseLabel = string(Spec.DoseLabel);
Metadata.RequestedRedistributionFraction = double(rho);
Metadata.RealizedRedistributionFraction = double(realizedRho);
Metadata.SourceCoreEnergyFractionOfMap = ...
    double(sourceCoreEnergyFraction);
Metadata.RealizedGlobalRedistributionFraction = double(realizedGlobalRho);
Metadata.CoreDefinition = "full-top-two-active-clusters";
Metadata.NumFragments = double(Spec.NumFragments);
Metadata.FWHMmm = double(Spec.FWHMmm);
Metadata.ExclusionRadiusMM = double(Spec.ExclusionRadiusMM);
Metadata.MinimumCenterDistanceMM = ...
    double(Spec.MinimumCenterDistanceMM);
Metadata.GaussianTruncationSigma = ...
    double(Spec.GaussianTruncationSigma);
Metadata.EqualizeFragmentEnergy = true;
Metadata.Mode = "redistribution";
Metadata.EligibleMaskMode = "cortical-gm-minus-artifact";
Metadata.CortexProbabilityThreshold = ...
    double(Spec.CortexProbabilityThreshold);
Metadata.CentersVoxel = State.CentersVoxel;
Metadata.CentersWorldMM = State.CentersWorldMM;
Metadata.FragmentSigns = State.FragmentSigns;
Metadata.EligibleVoxelCount = nnz(State.EligibleMask);
Metadata.CoreVoxelCount = nnz(State.CoreMask);
Metadata.RandomSeed = double(Context.RandomSeed);
end

function State = prepare_fragmentation_state(x, Context, Spec)
funcMask = logical(Context.FuncMask);
signalMask = logical(Context.SignalMask);
artifactMask = logical(Context.ArtifactMask);
gmMask = logical(Context.GMMask);
cortexProb = double(Context.CortexProb);
voxelSizeMM = double(Context.VoxelSizeMM(:)');

if ~isequal(size(x),size(gmMask)) || ~isequal(size(x),size(cortexProb))
    error('COMPASS:PerturbationSizeMismatch', ...
        'Cortical or gray-matter mask dimensions differ from the component.');
end

if numel(voxelSizeMM) < 3 || any(~isfinite(voxelSizeMM(1:3))) || ...
        any(voxelSizeMM(1:3) <= 0)
    error('COMPASS:InvalidVoxelDimensions', ...
        'Context.VoxelSizeMM must contain three positive values.');
end
voxelSizeMM = voxelSizeMM(1:3);

vox = x(funcMask);
mu = mean(vox, 'omitnan');
sig = std(vox, 0, 'omitnan');
if ~isfinite(sig) || sig <= eps
    error('COMPASS:InvalidSpatialBaseline', ...
        'Spatial component has zero or invalid standard deviation.');
end

z = zeros(size(x));
z(funcMask) = (vox - mu) ./ sig;
active = abs(z) >= double(Spec.CoreZThreshold) & funcMask;

corticalGM = gmMask & ...
    cortexProb >= double(Spec.CortexProbabilityThreshold) & funcMask;
% The source must match the morphology that SpatialEval evaluates: the
% top-two suprathreshold clusters anywhere inside the functional mask.
% Cortical-GM constraints apply to the destination fragments below, not to
% removal of the original core. Restricting the source to cortical GM can
% select only a tiny intersection of an otherwise dominant cluster and
% make rho=1 leave almost the entire original morphology intact.
coreMask = select_top_mass_clusters(active,abs(z),2);
coreMap = zeros(size(x));
xCentered = zeros(size(x));
xCentered(funcMask) = x(funcMask) - mu;
coreMap(coreMask) = xCentered(coreMask);

excluded = dilate_mask_mm(active, ...
    double(Spec.ExclusionRadiusMM), voxelSizeMM);

eligible = funcMask & signalMask & corticalGM & ~artifactMask & ~excluded;

if nnz(eligible) < Spec.NumFragments
    error('COMPASS:InsufficientFragmentLocations', ...
        ['Only %d eligible voxels are available for %d requested ', ...
         'fragments.'], nnz(eligible), Spec.NumFragments);
end

oldRng = rng;
rngCleanup = onCleanup(@() rng(oldRng));
rng(double(Context.RandomSeed), 'twister');

centers = choose_centers(eligible, double(Spec.NumFragments), ...
    double(Spec.MinimumCenterDistanceMM), voxelSizeMM);

signs = ones(size(centers,1),1);
signs(1:floor(size(centers,1)/2)) = -1;
signs = signs(randperm(numel(signs)));

sigmaMM = double(Spec.FWHMmm) / (2 * sqrt(2 * log(2)));
q = zeros(size(x));
for j = 1:size(centers,1)
    g = gaussian_blob(size(x), centers(j,:), voxelSizeMM, ...
        sigmaMM, double(Spec.GaussianTruncationSigma));
    g(~eligible) = 0;
    gNorm = norm(g(funcMask),2);
    if gNorm <= eps
        error('COMPASS:ZeroFragmentKernel', ...
            ['Gaussian fragment %d has zero energy after applying ', ...
             'the cortical-GM eligible mask.'],j);
    end
    g = g ./ gNorm;
    q = q + signs(j) .* g;
end
q(~eligible) = 0;

% Remove the pattern mean without leaking a constant offset into the
% excluded baseline core or artifact regions.
q(eligible) = q(eligible) - mean(q(eligible), 'omitnan');
q(~eligible) = 0;

if norm(q(funcMask),2) <= eps
    error('COMPASS:ZeroFragmentationPattern', ...
        'The constructed Gaussian fragmentation pattern has zero norm.');
end

State = struct();
State.Pattern = q;
State.EligibleMask = eligible;
State.CorticalGMMask = corticalGM;
State.CoreMask = coreMask;
State.CoreMap = coreMap;
State.CentersVoxel = centers;
State.FragmentSigns = signs;
State.CentersWorldMM = voxel_to_world(centers, Context);
clear rngCleanup;
end

function selected = select_top_mass_clusters(mask,weight,maxClusters)
selected = false(size(mask));
cc = bwconncomp(mask,26);
if cc.NumObjects == 0
    return
end
mass = zeros(cc.NumObjects,1);
for k = 1:cc.NumObjects
    mass(k) = sum(weight(cc.PixelIdxList{k}),'omitnan');
end
[~,order] = sort(mass,'descend');
order = order(1:min(maxClusters,numel(order)));
for k = order(:)'
    selected(cc.PixelIdxList{k}) = true;
end
end

function output = restore_centered_energy(candidate,baseline,funcMask)
baselineVoxels = baseline(funcMask);
baselineMean = mean(baselineVoxels,'omitnan');
baselineCentered = baselineVoxels - baselineMean;
targetNorm = norm(baselineCentered,2);

candidateVoxels = candidate(funcMask);
candidateCentered = candidateVoxels - ...
    mean(candidateVoxels,'omitnan');
candidateNorm = norm(candidateCentered,2);
if targetNorm <= eps || candidateNorm <= eps
    error('COMPASS:InvalidEnergyNormalization', ...
        'Cannot restore centered spatial-map energy from a zero norm.');
end

output = candidate;
output(funcMask) = baselineMean + ...
    candidateCentered .* (targetNorm/candidateNorm);
end

function expanded = dilate_mask_mm(mask, radiusMM, voxelSizeMM)
if radiusMM <= 0
    expanded = mask;
    return
end
r = ceil(radiusMM ./ voxelSizeMM);
[dx,dy,dz] = ndgrid(-r(1):r(1), -r(2):r(2), -r(3):r(3));
se = (dx .* voxelSizeMM(1)).^2 + ...
     (dy .* voxelSizeMM(2)).^2 + ...
     (dz .* voxelSizeMM(3)).^2 <= radiusMM^2;
expanded = imdilate(mask, se);
end

function centers = choose_centers(mask, nCenters, minDistanceMM, voxelSizeMM)
candidateLinear = find(mask);
order = candidateLinear(randperm(numel(candidateLinear)));
[cx,cy,cz] = ind2sub(size(mask), order);
candidates = [cx cy cz];

centers = zeros(nCenters,3);
nChosen = 0;
for k = 1:size(candidates,1)
    candidate = candidates(k,:);
    if nChosen > 0
        deltaMM = (centers(1:nChosen,:) - candidate) .* voxelSizeMM;
        distances = sqrt(sum(deltaMM.^2,2));
        if any(distances < minDistanceMM)
            continue
        end
    end
    nChosen = nChosen + 1;
    centers(nChosen,:) = candidate;
    if nChosen == nCenters
        break
    end
end

if nChosen < nCenters
    error('COMPASS:InsufficientSeparatedLocations', ...
        ['Could place only %d of %d Gaussian centers at the requested ', ...
         'minimum separation of %.3g mm.'], ...
        nChosen, nCenters, minDistanceMM);
end
end

function g = gaussian_blob(volSize, center, voxelSizeMM, sigmaMM, truncateSigma)
radiusMM = truncateSigma * sigmaMM;
r = ceil(radiusMM ./ voxelSizeMM);

xr = max(1,center(1)-r(1)):min(volSize(1),center(1)+r(1));
yr = max(1,center(2)-r(2)):min(volSize(2),center(2)+r(2));
zr = max(1,center(3)-r(3)):min(volSize(3),center(3)+r(3));
[xg,yg,zg] = ndgrid(xr,yr,zr);

d2 = ((xg-center(1))*voxelSizeMM(1)).^2 + ...
     ((yg-center(2))*voxelSizeMM(2)).^2 + ...
     ((zg-center(3))*voxelSizeMM(3)).^2;
local = exp(-0.5 .* d2 ./ sigmaMM^2);
local(d2 > radiusMM^2) = 0;

g = zeros(volSize);
g(xr,yr,zr) = local;
end

function world = voxel_to_world(centers, Context)
world = nan(size(centers));
if ~isfield(Context,'Affine') || isempty(Context.Affine)
    return
end
T = double(Context.Affine);
if ~isequal(size(T),[4 4]) || any(~isfinite(T(:)))
    return
end
homogeneous = [double(centers), ones(size(centers,1),1)];
mapped = homogeneous * T;
world = mapped(:,1:3);
end
