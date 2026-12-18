function Summary = summarize_COMPASS_perturbation_validation(inputValue)
%SUMMARIZE_COMPASS_PERTURBATION_VALIDATION Compact trajectory summaries.

R = resolve_result(inputValue);
T = R.TrialTable;
if isempty(T)
    error('COMPASS:EmptyPerturbationResults', ...
        'The perturbation trial table is empty.');
end

keys = unique(T(:,{'RunKey','IC','Replicate','Perturbation', ...
    'TargetPillar'}),'rows','stable');
records = repmat(empty_record(),height(keys),1);

for k = 1:height(keys)
    keep = T.RunKey == keys.RunKey(k) & T.IC == keys.IC(k) & ...
        T.Replicate == keys.Replicate(k) & ...
        T.Perturbation == keys.Perturbation(k);
    Q = sortrows(T(keep,:),'DoseIndex');

    if keys.TargetPillar(k) == "Spatial"
        dose = Q.SpatialDose;
        targetTier = Q.PerturbedSpatialTier;
        doseLabel = Q.SpatialDoseLabel(1);
    elseif keys.TargetPillar(k) == "Temporal"
        dose = Q.SpikeAmplitudeSD;
        targetTier = Q.PerturbedTemporalTier;
        doseLabel = "Outlier amplitude (SD)";
    else
        dose = Q.TissueDose;
        targetTier = Q.PerturbedTissueTier;
        doseLabel = Q.TissueDoseLabel(1);
    end

    priorityChanged = Q.PerturbedPriority ~= Q.BaselinePriority;
    tierChanged = targetTier ~= targetTier(1);
    records(k).RunKey = keys.RunKey(k);
    records(k).IC = keys.IC(k);
    records(k).Replicate = keys.Replicate(k);
    records(k).Perturbation = keys.Perturbation(k);
    records(k).TargetPillar = keys.TargetPillar(k);
    records(k).DoseLabel = doseLabel;
    records(k).BaselinePriority = Q.BaselinePriority(1);
    records(k).FinalPriority = Q.PerturbedPriority(end);
    records(k).BaselineTargetTier = targetTier(1);
    records(k).FinalTargetTier = targetTier(end);
    records(k).FirstTargetTierChangeDose = first_dose(dose,tierChanged);
    records(k).FirstPriorityChangeDose = first_dose(dose,priorityChanged);
    records(k).FirstTier2Dose = first_dose(dose,targetTier >= 2);
    records(k).FirstTier3Dose = first_dose(dose,targetTier >= 3);
    records(k).FirstTier4Dose = first_dose(dose,targetTier >= 4);
    records(k).FirstSustainedTier3Dose = ...
        first_sustained_dose(dose,targetTier >= 3);
    records(k).FirstSustainedTier4Dose = ...
        first_sustained_dose(dose,targetTier >= 4);
    records(k).FirstPriorityEDose = first_dose( ...
        dose,upper(string(Q.PerturbedPriority)) == "E");
    records(k).TierReversalCount = sum(diff(double(targetTier)) < 0);
    records(k).AnyNonTargetTierChange = any(Q.NonTargetTierChanged);
end

Summary = struct();
Summary.RunKey = string(R.RunKey);
Summary.TrajectoryTable = struct2table(records);
Summary.TrialTable = T;
Summary.DoseResponseTable = build_dose_response_table(T);
Summary.SpatialDoseResponse = Summary.DoseResponseTable( ...
    Summary.DoseResponseTable.TargetPillar == "Spatial",:);
Summary.TemporalDoseResponse = Summary.DoseResponseTable( ...
    Summary.DoseResponseTable.TargetPillar == "Temporal",:);
Summary.TissueDoseResponse = Summary.DoseResponseTable( ...
    Summary.DoseResponseTable.TargetPillar == "Tissue",:);

fprintf('\n============================================================\n');
fprintf('COMPASS PERTURBATION TRAJECTORY SUMMARY: %s\n',Summary.RunKey);
fprintf('============================================================\n');
disp(Summary.TrajectoryTable);
end

function D = build_dose_response_table(T)
dose = nan(height(T),1);
spatial = T.TargetPillar == "Spatial";
temporal = T.TargetPillar == "Temporal";
tissue = T.TargetPillar == "Tissue";
dose(spatial) = T.SpatialDose(spatial);
dose(temporal) = T.SpikeAmplitudeSD(temporal);
dose(tissue) = T.TissueDose(tissue);

keys = unique(table(T.Perturbation,T.TargetPillar,dose, ...
    'VariableNames',{'Perturbation','TargetPillar','Dose'}), ...
    'rows','stable');
keys = sortrows(keys,{'Perturbation','Dose'});
records = repmat(empty_dose_record(),height(keys),1);

for k = 1:height(keys)
    keep = T.Perturbation == keys.Perturbation(k) & ...
        T.TargetPillar == keys.TargetPillar(k) & ...
        dose == keys.Dose(k);
    Q = T(keep,:);

    if keys.TargetPillar(k) == "Spatial"
        targetTier = Q.PerturbedSpatialTier;
        baselineTier = Q.BaselineSpatialTier;
        doseLabel = Q.SpatialDoseLabel(1);
    elseif keys.TargetPillar(k) == "Temporal"
        targetTier = Q.PerturbedTemporalTier;
        baselineTier = Q.BaselineTemporalTier;
        doseLabel = "Outlier amplitude (SD)";
    else
        targetTier = Q.PerturbedTissueTier;
        baselineTier = Q.BaselineTissueTier;
        doseLabel = Q.TissueDoseLabel(1);
    end

    n = height(Q);
    priority = upper(string(Q.PerturbedPriority));
    records(k).Perturbation = keys.Perturbation(k);
    records(k).TargetPillar = keys.TargetPillar(k);
    records(k).Dose = keys.Dose(k);
    records(k).DoseLabel = doseLabel;
    records(k).NTrajectories = n;
    records(k).NComponents = numel(unique(Q.IC));
    records(k).MedianTargetTier = finite_median(targetTier);
    records(k).TargetTierWorsePct = percent_true(targetTier > baselineTier);
    records(k).PriorityChangedPct = percent_true( ...
        priority ~= upper(string(Q.BaselinePriority)));
    records(k).RetainedABPct = percent_true(ismember(priority,["A","B"]));
    records(k).PriorityEPct = percent_true(priority == "E");
    records(k).NonTargetTierChangedPct = percent_true( ...
        Q.NonTargetTierChanged);
    records(k).AnatomyChangedPct = percent_true(Q.AnatomyChanged);

    for tier = 1:4
        fieldName = sprintf('Tier%dPct',tier);
        records(k).(fieldName) = ...
            percent_true(targetTier == tier);
    end
    priorityCodes = ["A","B","C","D","E"];
    for j = 1:numel(priorityCodes)
        fieldName = char("Priority" + priorityCodes(j) + "Pct");
        records(k).(fieldName) = ...
            percent_true(priority == priorityCodes(j));
    end

    records(k).MedianNumClusters = finite_median(Q.NumClusters);
    records(k).MedianEffectiveClusterCount = ...
        finite_median(numeric_column(Q,'EffectiveClusterCount'));
    records(k).MedianMaterialClusterCount = ...
        finite_median(numeric_column(Q,'MaterialClusterCount'));
    records(k).DistributedFragmentPct = ...
        percent_true(logical_column(Q,'DistributedFragmentConcern'));
    records(k).SevereDistributedFragmentPct = ...
        percent_true(logical_column(Q,'SevereDistributedFragmentConcern'));
    records(k).MedianLargestClusterMassFrac = ...
        finite_median(Q.LargestClusterMassFrac);
    records(k).MedianTop2MassFrac = finite_median(Q.Top2MassFrac);
    records(k).Q25Top2MassFrac = finite_quantile(Q.Top2MassFrac,0.25);
    records(k).Q75Top2MassFrac = finite_quantile(Q.Top2MassFrac,0.75);
    records(k).MedianSmallClusterMassFrac = ...
        finite_median(Q.SmallClusterMassFrac);

    records(k).MedianTemporalExcessKurtosis = ...
        finite_median(Q.TemporalExcessKurtosis);
    records(k).Q25TemporalExcessKurtosis = ...
        finite_quantile(Q.TemporalExcessKurtosis,0.25);
    records(k).Q75TemporalExcessKurtosis = ...
        finite_quantile(Q.TemporalExcessKurtosis,0.75);
    records(k).MedianSpikeFracZ3 = finite_median(Q.SpikeFrac_Z3);
    records(k).MedianSpikeFracZ4 = finite_median(Q.SpikeFrac_Z4);
    records(k).MedianDerivativeSpikeFracZ3 = ...
        finite_median(Q.DerivativeSpikeFrac_Z3);
    records(k).MedianDerivativeSpikeFracZ4 = ...
        finite_median(Q.DerivativeSpikeFrac_Z4);
    records(k).MedianMaxAbsTemporalZ = ...
        finite_median(Q.MaxAbsTemporalZ);
    records(k).MedianSignalEnergyFrac = ...
        finite_median(numeric_column(Q,'EnergySignalFrac'));
    records(k).MedianSignalActivationFrac = ...
        finite_median(numeric_column(Q,'ActivationSignalFrac'));
    records(k).MedianArtifactEnergyFrac = ...
        finite_median(numeric_column(Q,'ArtifactEnergyFrac'));
    records(k).Q25ArtifactEnergyFrac = ...
        finite_quantile(numeric_column(Q,'ArtifactEnergyFrac'),0.25);
    records(k).Q75ArtifactEnergyFrac = ...
        finite_quantile(numeric_column(Q,'ArtifactEnergyFrac'),0.75);
    records(k).MedianArtifactActivationFrac = ...
        finite_median(numeric_column(Q,'ArtifactActivationFrac'));
    records(k).Q25ArtifactActivationFrac = ...
        finite_quantile(numeric_column(Q,'ArtifactActivationFrac'),0.25);
    records(k).Q75ArtifactActivationFrac = ...
        finite_quantile(numeric_column(Q,'ArtifactActivationFrac'),0.75);
    records(k).HardArtifactTissuePct = ...
        percent_true(logical_column(Q,'HardArtifactTissue'));
    records(k).MedianRealizedSignalMassFraction = ...
        finite_median(numeric_column(Q,'RealizedSignalMassFraction'));
    records(k).MedianMassBalanceError = ...
        finite_median(numeric_column(Q, ...
        'PreNormalizationMassBalanceError'));
end

D = struct2table(records);
end

function value = percent_true(x)
x = logical(x);
if isempty(x)
    value = NaN;
else
    value = 100 * mean(x);
end
end

function value = finite_median(x)
x = double(x(:));
x = x(isfinite(x));
if isempty(x)
    value = NaN;
else
    value = median(x);
end
end

function value = finite_quantile(x,p)
x = double(x(:));
x = sort(x(isfinite(x)));
if isempty(x)
    value = NaN;
elseif isscalar(x)
    value = x;
else
    position = 1 + (numel(x)-1)*p;
    lowerIndex = floor(position);
    upperIndex = ceil(position);
    weight = position-lowerIndex;
    value = x(lowerIndex)*(1-weight) + x(upperIndex)*weight;
end
end

function value = numeric_column(T,name)
if ismember(name,T.Properties.VariableNames)
    value = double(T.(name));
else
    value = NaN(height(T),1);
end
end

function value = logical_column(T,name)
if ismember(name,T.Properties.VariableNames)
    value = logical(T.(name));
else
    value = false(height(T),1);
end
end

function R = resolve_result(inputValue)
if isstruct(inputValue) && isfield(inputValue,'TrialTable')
    R = inputValue;
    return
end
fileName = string(inputValue);
if ~isscalar(fileName) || ~isfile(fileName)
    error('COMPASS:InvalidPerturbationResult', ...
        'Input must be a result structure or saved result MAT file.');
end
S = load(fileName,'PerturbationResults');
if ~isfield(S,'PerturbationResults')
    error('COMPASS:InvalidPerturbationResult', ...
        'MAT file does not contain PerturbationResults.');
end
R = S.PerturbationResults;
end

function value = first_dose(dose,condition)
idx = find(condition,1,'first');
if isempty(idx)
    value = NaN;
else
    value = dose(idx);
end
end

function value = first_sustained_dose(dose,condition)
condition = logical(condition(:));
dose = double(dose(:));
value = NaN;
for k = 1:numel(condition)
    if condition(k) && all(condition(k:end))
        value = dose(k);
        return
    end
end
end

function record = empty_record()
record = struct('RunKey',"",'IC',NaN,'Replicate',NaN, ...
    'Perturbation',"",'TargetPillar',"",'DoseLabel',"", ...
    'BaselinePriority',"",'FinalPriority',"", ...
    'BaselineTargetTier',NaN,'FinalTargetTier',NaN, ...
    'FirstTargetTierChangeDose',NaN,'FirstPriorityChangeDose',NaN, ...
    'FirstTier2Dose',NaN,'FirstTier3Dose',NaN,'FirstTier4Dose',NaN, ...
    'FirstSustainedTier3Dose',NaN,'FirstSustainedTier4Dose',NaN, ...
    'FirstPriorityEDose',NaN,'TierReversalCount',NaN, ...
    'AnyNonTargetTierChange',false);
end

function record = empty_dose_record()
record = struct( ...
    'Perturbation',"",'TargetPillar',"",'Dose',NaN,'DoseLabel',"", ...
    'NTrajectories',NaN,'NComponents',NaN,'MedianTargetTier',NaN, ...
    'TargetTierWorsePct',NaN,'PriorityChangedPct',NaN, ...
    'RetainedABPct',NaN, ...
    'NonTargetTierChangedPct',NaN,'AnatomyChangedPct',NaN, ...
    'Tier1Pct',NaN,'Tier2Pct',NaN,'Tier3Pct',NaN,'Tier4Pct',NaN, ...
    'PriorityAPct',NaN,'PriorityBPct',NaN,'PriorityCPct',NaN, ...
    'PriorityDPct',NaN,'PriorityEPct',NaN, ...
    'MedianNumClusters',NaN,'MedianEffectiveClusterCount',NaN, ...
    'MedianMaterialClusterCount',NaN, ...
    'DistributedFragmentPct',NaN,'SevereDistributedFragmentPct',NaN, ...
    'MedianLargestClusterMassFrac',NaN, ...
    'MedianTop2MassFrac',NaN,'Q25Top2MassFrac',NaN, ...
    'Q75Top2MassFrac',NaN,'MedianSmallClusterMassFrac',NaN, ...
    'MedianTemporalExcessKurtosis',NaN, ...
    'Q25TemporalExcessKurtosis',NaN, ...
    'Q75TemporalExcessKurtosis',NaN, ...
    'MedianSpikeFracZ3',NaN,'MedianSpikeFracZ4',NaN, ...
    'MedianDerivativeSpikeFracZ3',NaN, ...
    'MedianDerivativeSpikeFracZ4',NaN, ...
    'MedianMaxAbsTemporalZ',NaN, ...
    'MedianSignalEnergyFrac',NaN, ...
    'MedianSignalActivationFrac',NaN, ...
    'MedianArtifactEnergyFrac',NaN, ...
    'Q25ArtifactEnergyFrac',NaN,'Q75ArtifactEnergyFrac',NaN, ...
    'MedianArtifactActivationFrac',NaN, ...
    'Q25ArtifactActivationFrac',NaN, ...
    'Q75ArtifactActivationFrac',NaN, ...
    'HardArtifactTissuePct',NaN, ...
    'MedianRealizedSignalMassFraction',NaN, ...
    'MedianMassBalanceError',NaN);
end
