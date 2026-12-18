function [TemporalEval, T_temporal] = evaluate_COMPASS_temporal( ...
    ic_temporal_data, nSpatialComponents, repetitionTime, configOverride)
%EVALUATE_COMPASS_TEMPORAL Evaluate aggregate component time courses.
%   [EVALUATION, TABLE] = EVALUATE_COMPASS_TEMPORAL(TIME_COURSES, N, TR)
%   computes the temporal diagnostics for N components. TR-dependent
%   features are disabled when TR is empty, nonfinite, or nonpositive.
%   A fourth input overrides fields in the reference temporal policy.

if nargin < 2
    nSpatialComponents = [];
end
if nargin < 3 || isempty(repetitionTime)
    repetitionTime = NaN;
end
if nargin < 4 || isempty(configOverride)
    configOverride = struct();
end

fprintf('\n============================================================\n');
fprintf('Running temporal evaluation\n');
fprintf('Category: Temporal regularity / aggregate diagnostics\n');
fprintf('============================================================\n');

% ------------------------------------------------------------
% Configuration
% ------------------------------------------------------------

referenceConfig = make_COMPASS_reference_config();
TemporalConfig = referenceConfig.Temporal;

% ------------------------------------------------------------
% TR-dependent spectral features
%
% These are computed only if TR is a positive scalar and
% use_TR_dependent_features = true.
%
% Spectral features are retained as diagnostics and do not affect tiers.
% ------------------------------------------------------------

% Use the dataset-specific TR supplied by run_COMPASS_dataset (or by an
% interactive caller). Do not silently substitute a dataset-independent TR.
if isnumeric(repetitionTime) && isscalar(repetitionTime) && ...
        isfinite(repetitionTime) && repetitionTime > 0
    TemporalConfig.TR = double(repetitionTime);
    TemporalConfig.use_TR_dependent_features = true;
else
    TemporalConfig.TR = NaN;
    TemporalConfig.use_TR_dependent_features = false;
    warning('COMPASS:TemporalTRUnavailable', ...
        ['A valid dataset TR was not supplied. TR-dependent temporal ', ...
         'features will be reported as unavailable.']);
end

% Dataset TR is a runtime input rather than a policy threshold.
runtime_TR = TemporalConfig.TR;
runtime_use_TR = TemporalConfig.use_TR_dependent_features;
TemporalConfig = merge_COMPASS_config(TemporalConfig, configOverride);
TemporalConfig.TR = runtime_TR;
TemporalConfig.use_TR_dependent_features = runtime_use_TR;

% ------------------------------------------------------------
% Prepare time-course matrix
% ------------------------------------------------------------

TimeCourses = coerce_ic_timecourses(ic_temporal_data, nSpatialComponents);

n_timepoints = size(TimeCourses, 1);
nIC = size(TimeCourses, 2);

fprintf('\nTime-course matrix size: %d time points x %d components\n', n_timepoints, nIC);

if n_timepoints < TemporalConfig.min_timepoints
    warning('Very few time points detected. Temporal features may be unstable.');
end

% ------------------------------------------------------------
% Compute temporal features
% ------------------------------------------------------------

TemporalObjects = compute_temporal_features(TimeCourses, TemporalConfig);

% ------------------------------------------------------------
% Build temporal tiers / profiles
% ------------------------------------------------------------

[T_temporal, TemporalTiers] = build_temporal_tiers( ...
    TemporalObjects.Features, TemporalConfig);

% ------------------------------------------------------------
% Store outputs
% ------------------------------------------------------------

TemporalEval = struct();

TemporalEval.Config = TemporalConfig;
TemporalEval.TimeCourses = TimeCourses;
TemporalEval.Features = TemporalObjects.Features;
TemporalEval.Tiers = TemporalTiers;
TemporalEval.Tables.TemporalTier = T_temporal;
TemporalEval.Notes = [
    "Temporal features are group-level / aggregate diagnostics."
    "TR-dependent spectral features are computed only when enabled with a valid TR; they are diagnostic only by default."
];

fprintf('\nTop 30 components by temporal diagnostic tier:\n');
disp(T_temporal(1:min(30,height(T_temporal)), :));

fprintf('\nTemporal tier counts:\n');
disp(groupcounts(T_temporal, 'TemporalTier'));

fprintf('\nTemporal evaluation complete.\n');

end

% ============================================================
% Local functions
% ============================================================

function TimeCourses = coerce_ic_timecourses(raw_temporal_data, nIC_spatial)

    x = squeeze(double(raw_temporal_data));

    if isempty(x)
        error('ic_temporal_data is empty after squeeze.');
    end

    if isvector(x)
        TimeCourses = x(:);
        return;
    end

    if ~ismatrix(x)
        dims = size(x);

        if ~isempty(nIC_spatial)
            ic_dim = find(dims == nIC_spatial, 1);

            if ~isempty(ic_dim)
                order = [setdiff(1:ndims(x), ic_dim), ic_dim];
                x_perm = permute(x, order);
                TimeCourses = reshape(x_perm, [], nIC_spatial);
                return;
            end
        end

        x = reshape(x, size(x,1), []);
    end

    if ~isempty(nIC_spatial)
        if size(x,2) == nIC_spatial
            TimeCourses = x;
            return;
        elseif size(x,1) == nIC_spatial
            TimeCourses = x';
            return;
        end
    end

    % Aggregate files ordinarily contain more time points than components.
    if size(x,1) >= size(x,2)
        TimeCourses = x;
    else
        TimeCourses = x';
    end

end

function TemporalObjects = compute_temporal_features(TimeCourses, TemporalConfig)

    [~, nIC] = size(TimeCourses);

    TR_valid = ...
        TemporalConfig.use_TR_dependent_features && ...
        isnumeric(TemporalConfig.TR) && ...
        isscalar(TemporalConfig.TR) && ...
        isfinite(TemporalConfig.TR) && ...
        TemporalConfig.TR > 0;

    if TR_valid
        TR = TemporalConfig.TR;
        nyquist = 1 / (2 * TR);

        fprintf('\nTR-dependent spectral diagnostics ENABLED.\n');
        fprintf('TR = %.6f seconds; Nyquist = %.6f Hz\n', TR, nyquist);

        if nyquist < TemporalConfig.low_band(2)
            warning(['Nyquist frequency is below the low-band upper edge. ', ...
                     'LFPR/spectral band features will be mostly unusable.']);
        elseif nyquist < TemporalConfig.broad_band(2)
            warning(['Nyquist frequency is below the broad-band upper edge. ', ...
                     'LFPR_008_over_015 will be set to NaN.']);
        elseif (nyquist - TemporalConfig.broad_band(2)) < TemporalConfig.nyquist_warning_margin_hz
            warning(['Broad band upper edge is close to Nyquist. ', ...
                     'LFPR is mathematically valid but should be interpreted cautiously.']);
        end

        fprintf('Spectral features are diagnostic only and do not affect tiering.\n');

    else
        TR = NaN;
        nyquist = NaN;

        fprintf('\nTR-dependent spectral diagnostics DISABLED.\n');
        fprintf('Set TemporalConfig.TR and TemporalConfig.use_TR_dependent_features=true to compute them.\n');
    end

    FeatureLabels = { ...
        'NTimepoints', ...
        'TemporalMean', ...
        'TemporalStd', ...
        'Lag1Autocorr', ...
        'Lag2Autocorr', ...
        'Lag3Autocorr', ...
        'ACF_6sec', ...
        'ACF_12sec', ...
        'ACTimeConstantSec', ...
        'TemporalKurtosis', ...
        'TemporalExcessKurtosis', ...
        'SpikeFrac_Z3', ...
        'SpikeFrac_Z4', ...
        'MaxAbsTemporalZ', ...
        'MeanAbsDiff', ...
        'RMSDiff', ...
        'DerivativeSpikeFrac_Z3', ...
        'DerivativeSpikeFrac_Z4', ...
        'MaxAbsDerivativeZ', ...
        'SpectralCentroid', ...
        'SpectralEntropy', ...
        'PeakFrequency', ...
        'Power_001_008', ...
        'Power_008_015', ...
        'Power_001_015', ...
        'LFPR_008_over_015', ...
        'MidRatio_008_015', ...
        'HighPower_015_to_Nyquist', ...
        'HighRatio_015_to_Nyquist', ...
        'NyquistFrequency' ...
    };

    FeatureMat = NaN(nIC, numel(FeatureLabels));

    fprintf('\nComputing temporal features for %d components...\n', nIC);

    for ic = 1:nIC

        tc_raw = TimeCourses(:,ic);
        finite_idx = isfinite(tc_raw);
        tc = tc_raw(finite_idx);

        n = numel(tc);

        if n < TemporalConfig.min_timepoints
            FeatureMat(ic,1) = n;
            continue;
        end

        mu = mean(tc);
        sig = std(tc);

        if sig <= eps
            FeatureMat(ic,1) = n;
            FeatureMat(ic,2) = mu;
            FeatureMat(ic,3) = sig;
            continue;
        end

        ztc = (tc - mu) ./ sig;

        Lag1 = lag_autocorr(ztc, 1);
        Lag2 = lag_autocorr(ztc, 2);
        Lag3 = lag_autocorr(ztc, 3);

        if TR_valid
            lag6 = max(1, round(6 / TR));
            lag12 = max(1, round(12 / TR));

            ACF_6sec = lag_autocorr(ztc, lag6);
            ACF_12sec = lag_autocorr(ztc, lag12);

            if Lag1 > 0 && Lag1 < 1
                ACTimeConstantSec = -TR / log(Lag1);
            else
                ACTimeConstantSec = NaN;
            end
        else
            ACF_6sec = NaN;
            ACF_12sec = NaN;
            ACTimeConstantSec = NaN;
        end

        K = mean(ztc.^4);
        ExcessK = K - 3;

        SpikeFrac_Z3 = mean(abs(ztc) >= TemporalConfig.spike_z_thresh_3);
        SpikeFrac_Z4 = mean(abs(ztc) >= TemporalConfig.spike_z_thresh_4);
        MaxAbsTemporalZ = max(abs(ztc));

        dtc = diff(ztc);
        MeanAbsDiff = mean(abs(dtc));
        RMSDiff = sqrt(mean(dtc.^2));

        if std(dtc) > eps
            zdtc = (dtc - mean(dtc)) ./ std(dtc);
            DerivativeSpikeFrac_Z3 = mean(abs(zdtc) >= TemporalConfig.derivative_spike_z_thresh_3);
            DerivativeSpikeFrac_Z4 = mean(abs(zdtc) >= TemporalConfig.derivative_spike_z_thresh_4);
            MaxAbsDerivativeZ = max(abs(zdtc));
        else
            DerivativeSpikeFrac_Z3 = 0;
            DerivativeSpikeFrac_Z4 = 0;
            MaxAbsDerivativeZ = 0;
        end

        SpectralCentroid = NaN;
        SpectralEntropy = NaN;
        PeakFrequency = NaN;
        Power_001_008 = NaN;
        Power_008_015 = NaN;
        Power_001_015 = NaN;
        LFPR_008_over_015 = NaN;
        MidRatio_008_015 = NaN;
        HighPower_015_to_Nyquist = NaN;
        HighRatio_015_to_Nyquist = NaN;

        if TR_valid

            [freq, psd] = simple_periodogram(ztc, TR);

            spectral_idx = freq >= 0.01 & freq <= nyquist & psd > 0;

            if nnz(spectral_idx) >= 2
                f_use = freq(spectral_idx);
                p_use = psd(spectral_idx);

                p_sum = sum(p_use) + eps;

                SpectralCentroid = sum(f_use .* p_use) / p_sum;

                p_norm = p_use / p_sum;
                SpectralEntropy = -sum(p_norm .* log(p_norm + eps)) / log(numel(p_norm));

                [~, pk_idx] = max(p_use);
                PeakFrequency = f_use(pk_idx);
            end

            Power_001_008 = band_power_if_available(freq, psd, TemporalConfig.low_band, TemporalConfig.min_band_bins);
            Power_008_015 = band_power_if_available(freq, psd, TemporalConfig.mid_band, TemporalConfig.min_band_bins);
            Power_001_015 = band_power_if_available(freq, psd, TemporalConfig.broad_band, TemporalConfig.min_band_bins);

            if isfinite(Power_001_008) && isfinite(Power_001_015) && Power_001_015 > 0
                LFPR_008_over_015 = Power_001_008 / Power_001_015;
            end

            if isfinite(Power_008_015) && isfinite(Power_001_015) && Power_001_015 > 0
                MidRatio_008_015 = Power_008_015 / Power_001_015;
            end

            % High-frequency power above 0.15 Hz is only meaningful if there is
            % a sufficiently wide frequency range between 0.15 and Nyquist.
            % For TR=3, Nyquist is 0.1667, so this is intentionally ignored.
            high_band = [0.15 nyquist];

            if high_band(2) > high_band(1) && ...
                    (high_band(2) - high_band(1)) >= TemporalConfig.min_high_band_width_hz

                HighPower_015_to_Nyquist = band_power_if_available(freq, psd, high_band, TemporalConfig.min_band_bins);

                if isfinite(HighPower_015_to_Nyquist) && isfinite(Power_001_015)
                    denom = Power_001_015 + HighPower_015_to_Nyquist + eps;
                    HighRatio_015_to_Nyquist = HighPower_015_to_Nyquist / denom;
                end

            else
                HighPower_015_to_Nyquist = NaN;
                HighRatio_015_to_Nyquist = NaN;
            end
        end

        FeatureMat(ic,:) = [ ...
            n, ...
            mu, ...
            sig, ...
            Lag1, ...
            Lag2, ...
            Lag3, ...
            ACF_6sec, ...
            ACF_12sec, ...
            ACTimeConstantSec, ...
            K, ...
            ExcessK, ...
            SpikeFrac_Z3, ...
            SpikeFrac_Z4, ...
            MaxAbsTemporalZ, ...
            MeanAbsDiff, ...
            RMSDiff, ...
            DerivativeSpikeFrac_Z3, ...
            DerivativeSpikeFrac_Z4, ...
            MaxAbsDerivativeZ, ...
            SpectralCentroid, ...
            SpectralEntropy, ...
            PeakFrequency, ...
            Power_001_008, ...
            Power_008_015, ...
            Power_001_015, ...
            LFPR_008_over_015, ...
            MidRatio_008_015, ...
            HighPower_015_to_Nyquist, ...
            HighRatio_015_to_Nyquist, ...
            nyquist ...
        ];

        if mod(ic,10) == 0
            fprintf('  %d / %d done\n', ic, nIC);
        end

    end

    Features = array2table(FeatureMat, 'VariableNames', FeatureLabels);
    Features.IC = (1:nIC)';
    Features = movevars(Features, 'IC', 'Before', 1);

    TemporalObjects = struct();

    TemporalObjects.Features = Features;
    TemporalObjects.Parameters.TR_valid = TR_valid;
    TemporalObjects.Parameters.TR = TR;
    TemporalObjects.Parameters.NyquistFrequency = nyquist;
    TemporalObjects.Parameters.FeatureLabels = FeatureLabels;

end

function [T_temporal, TemporalTiers] = build_temporal_tiers(Features, TemporalConfig)

    nIC = height(Features);

    TR_spectral_enabled = ...
        TemporalConfig.use_TR_dependent_features && ...
        isnumeric(TemporalConfig.TR) && ...
        isscalar(TemporalConfig.TR) && ...
        isfinite(TemporalConfig.TR) && ...
        TemporalConfig.TR > 0;

    % ------------------------------------------------------------
    % Spike / outlier flags
    % ------------------------------------------------------------

    SpikeConcern_raw = ...
        Features.SpikeFrac_Z3 >= TemporalConfig.spike_frac_concern | ...
        Features.SpikeFrac_Z4 >= TemporalConfig.spike_frac_z4_concern;

    SevereSpikeConcern_raw = ...
        Features.SpikeFrac_Z3 >= TemporalConfig.spike_frac_severe | ...
        Features.SpikeFrac_Z4 >= TemporalConfig.spike_frac_z4_severe | ...
        Features.MaxAbsTemporalZ >= TemporalConfig.max_abs_z_severe;

    SpikeConcern = SpikeConcern_raw;
    SevereSpikeConcern = SevereSpikeConcern_raw;

    % ------------------------------------------------------------
    % Derivative / jumpiness flags
    % ------------------------------------------------------------

    DerivativeSpikeConcern_raw = ...
        Features.DerivativeSpikeFrac_Z3 >= TemporalConfig.derivative_spike_frac_concern | ...
        Features.DerivativeSpikeFrac_Z4 >= TemporalConfig.derivative_spike_frac_concern;

    SevereDerivativeSpikeConcern_raw = ...
        Features.DerivativeSpikeFrac_Z3 >= TemporalConfig.derivative_spike_frac_severe | ...
        Features.DerivativeSpikeFrac_Z4 >= TemporalConfig.derivative_spike_frac_severe | ...
        Features.MaxAbsDerivativeZ >= TemporalConfig.max_abs_derivative_z_severe;

    DerivativeSpikeConcern = DerivativeSpikeConcern_raw;
    SevereDerivativeSpikeConcern = SevereDerivativeSpikeConcern_raw;

    % ------------------------------------------------------------
    % Heavy-tail / kurtosis flags
    % ------------------------------------------------------------

    KurtosisConcern_raw = ...
        Features.TemporalExcessKurtosis >= TemporalConfig.excess_kurtosis_concern;

    SevereKurtosisConcern_raw = ...
        Features.TemporalExcessKurtosis >= TemporalConfig.excess_kurtosis_severe;

    KurtosisConcern = KurtosisConcern_raw;
    SevereKurtosisConcern = SevereKurtosisConcern_raw;

    % ------------------------------------------------------------
    % Autocorrelation flags
    %
    % Computed and reported, but not used for tiering.
    % ------------------------------------------------------------

    LowAutocorrConcern_raw = ...
        Features.Lag1Autocorr <= TemporalConfig.low_lag1_autocorr_thresh;

    ExtremeAutocorrConcern_raw = ...
        Features.Lag1Autocorr >= TemporalConfig.extreme_lag1_autocorr_thresh;

    % ------------------------------------------------------------
    % Spectral flags
    %
    % Computed and reported, but not used for tiering.
    % ------------------------------------------------------------

    if TR_spectral_enabled

        sc = Features.SpectralCentroid;
        se = Features.SpectralEntropy;

        sc_valid = sc(isfinite(sc));
        se_valid = se(isfinite(se));

        if isempty(sc_valid)
            high_centroid_thresh = Inf;
        else
            high_centroid_thresh = prctile(sc_valid, TemporalConfig.high_spectral_centroid_percentile);
        end

        if isempty(se_valid)
            high_entropy_thresh = Inf;
        else
            high_entropy_thresh = prctile(se_valid, TemporalConfig.high_spectral_entropy_percentile);
        end

        HighSpectralCentroidConcern_raw = sc >= high_centroid_thresh;
        HighSpectralEntropyConcern_raw = se >= high_entropy_thresh;

    else

        high_centroid_thresh = NaN;
        high_entropy_thresh = NaN;

        HighSpectralCentroidConcern_raw = false(nIC,1);
        HighSpectralEntropyConcern_raw = false(nIC,1);

    end

    % ------------------------------------------------------------
    % Final concern logic
    %
    % Default tiering is driven by robust generic time-domain artifacts:
    % spikes, jumps, and heavy-tailed behavior.
    % Spectral/autocorrelation features remain diagnostic only.
    % ------------------------------------------------------------

    SevereTemporalConcern = ...
        SevereSpikeConcern | ...
        SevereDerivativeSpikeConcern | ...
        SevereKurtosisConcern;

    ConcernCount = ...
        double(SpikeConcern) + ...
        double(DerivativeSpikeConcern) + ...
        double(KurtosisConcern);

    TemporalTier = zeros(nIC,1);

    TemporalTier(ConcernCount == 0) = 1;
    TemporalTier(ConcernCount == 1) = 2;
    TemporalTier(ConcernCount >= 2) = 3;
    TemporalTier(SevereTemporalConcern) = 4;

    TemporalTierLabel = strings(nIC,1);

    TemporalTierLabel(TemporalTier == 1) = "temporally regular aggregate diagnostic";
    TemporalTierLabel(TemporalTier == 2) = "mild temporal instability concern";
    TemporalTierLabel(TemporalTier == 3) = "multiple temporal instability concerns";
    TemporalTierLabel(TemporalTier == 4) = "severe spiky/jumpy/heavy-tailed concern";

    % ------------------------------------------------------------
    % Human-readable profile
    %
    % This profile can mention diagnostic spectral/autocorr patterns even
    % when they do not affect tiering.
    % ------------------------------------------------------------

    TemporalProfile = strings(nIC,1);

    for ic = 1:nIC

        if SevereSpikeConcern_raw(ic) || SevereDerivativeSpikeConcern_raw(ic)
            TemporalProfile(ic) = "severe spiky/jumpy";
        elseif SevereKurtosisConcern_raw(ic)
            TemporalProfile(ic) = "severe heavy-tailed/outlier-prone";
        elseif SpikeConcern_raw(ic) || DerivativeSpikeConcern_raw(ic)
            TemporalProfile(ic) = "spiky/jumpy";
        elseif KurtosisConcern_raw(ic)
            TemporalProfile(ic) = "heavy-tailed/outlier-prone";
        elseif HighSpectralCentroidConcern_raw(ic) && HighSpectralEntropyConcern_raw(ic)
            TemporalProfile(ic) = "fast and spectrally flat diagnostic";
        elseif HighSpectralCentroidConcern_raw(ic)
            TemporalProfile(ic) = "fast-spectrum diagnostic";
        elseif HighSpectralEntropyConcern_raw(ic)
            TemporalProfile(ic) = "spectrally flat diagnostic";
        elseif LowAutocorrConcern_raw(ic)
            TemporalProfile(ic) = "low-autocorr diagnostic";
        elseif ExtremeAutocorrConcern_raw(ic)
            TemporalProfile(ic) = "extreme-autocorr/drift diagnostic";
        else
            TemporalProfile(ic) = "regular aggregate time course";
        end

    end

    % ------------------------------------------------------------
    % Output table
    % ------------------------------------------------------------

    T_temporal = table( ...
        Features.IC, ...
        TemporalTier(:), ...
        TemporalTierLabel(:), ...
        TemporalProfile(:), ...
        Features.NTimepoints, ...
        Features.Lag1Autocorr, ...
        Features.Lag2Autocorr, ...
        Features.Lag3Autocorr, ...
        Features.ACF_6sec, ...
        Features.ACF_12sec, ...
        Features.ACTimeConstantSec, ...
        Features.TemporalKurtosis, ...
        Features.TemporalExcessKurtosis, ...
        Features.SpikeFrac_Z3, ...
        Features.SpikeFrac_Z4, ...
        Features.MaxAbsTemporalZ, ...
        Features.MeanAbsDiff, ...
        Features.RMSDiff, ...
        Features.DerivativeSpikeFrac_Z3, ...
        Features.DerivativeSpikeFrac_Z4, ...
        Features.MaxAbsDerivativeZ, ...
        Features.SpectralCentroid, ...
        Features.SpectralEntropy, ...
        Features.PeakFrequency, ...
        Features.LFPR_008_over_015, ...
        Features.MidRatio_008_015, ...
        Features.HighRatio_015_to_Nyquist, ...
        ConcernCount(:), ...
        SpikeConcern_raw(:), ...
        DerivativeSpikeConcern_raw(:), ...
        KurtosisConcern_raw(:), ...
        LowAutocorrConcern_raw(:), ...
        ExtremeAutocorrConcern_raw(:), ...
        HighSpectralCentroidConcern_raw(:), ...
        HighSpectralEntropyConcern_raw(:), ...
        SevereTemporalConcern(:), ...
        'VariableNames', { ...
            'IC', ...
            'TemporalTier', ...
            'TemporalTierLabel', ...
            'TemporalProfile', ...
            'NTimepoints', ...
            'Lag1Autocorr', ...
            'Lag2Autocorr', ...
            'Lag3Autocorr', ...
            'ACF_6sec', ...
            'ACF_12sec', ...
            'ACTimeConstantSec', ...
            'TemporalKurtosis', ...
            'TemporalExcessKurtosis', ...
            'SpikeFrac_Z3', ...
            'SpikeFrac_Z4', ...
            'MaxAbsTemporalZ', ...
            'MeanAbsDiff', ...
            'RMSDiff', ...
            'DerivativeSpikeFrac_Z3', ...
            'DerivativeSpikeFrac_Z4', ...
            'MaxAbsDerivativeZ', ...
            'SpectralCentroid', ...
            'SpectralEntropy', ...
            'PeakFrequency', ...
            'LFPR_008_over_015', ...
            'MidRatio_008_015', ...
            'HighRatio_015_to_Nyquist', ...
            'ConcernCount', ...
            'SpikeConcern', ...
            'DerivativeSpikeConcern', ...
            'KurtosisConcern', ...
            'LowAutocorrDiagnostic', ...
            'ExtremeAutocorrDiagnostic', ...
            'HighSpectralCentroidDiagnostic', ...
            'HighSpectralEntropyDiagnostic', ...
            'SevereTemporalConcern' ...
        } ...
    );

    T_temporal = sortrows(T_temporal, ...
        {'TemporalTier','ConcernCount','SpikeFrac_Z3','DerivativeSpikeFrac_Z3','TemporalExcessKurtosis'}, ...
        {'ascend','ascend','ascend','ascend','ascend'});

    % ------------------------------------------------------------
    % Store tier outputs
    % ------------------------------------------------------------

    TemporalTiers = struct();

    TemporalTiers.Tier = TemporalTier;
    TemporalTiers.Label = TemporalTierLabel;
    TemporalTiers.Profile = TemporalProfile;
    TemporalTiers.ConcernCount = ConcernCount;

    TemporalTiers.Flags.SpikeConcern = SpikeConcern_raw;
    TemporalTiers.Flags.SevereSpikeConcern = SevereSpikeConcern_raw;

    TemporalTiers.Flags.DerivativeSpikeConcern = DerivativeSpikeConcern_raw;
    TemporalTiers.Flags.SevereDerivativeSpikeConcern = SevereDerivativeSpikeConcern_raw;

    TemporalTiers.Flags.KurtosisConcern = KurtosisConcern_raw;
    TemporalTiers.Flags.SevereKurtosisConcern = SevereKurtosisConcern_raw;

    TemporalTiers.Flags.LowAutocorrDiagnostic = LowAutocorrConcern_raw;
    TemporalTiers.Flags.ExtremeAutocorrDiagnostic = ExtremeAutocorrConcern_raw;

    TemporalTiers.Flags.HighSpectralCentroidDiagnostic = HighSpectralCentroidConcern_raw;
    TemporalTiers.Flags.HighSpectralEntropyDiagnostic = HighSpectralEntropyConcern_raw;

    TemporalTiers.Flags.SevereTemporalConcern = SevereTemporalConcern;

    TemporalTiers.Thresholds.HighSpectralCentroid = high_centroid_thresh;
    TemporalTiers.Thresholds.HighSpectralEntropy = high_entropy_thresh;

end


function r = lag_autocorr(x, lag)

    x = x(:);
    n = numel(x);

    if lag >= n || lag < 1
        r = NaN;
        return;
    end

    a = x(1:end-lag);
    b = x(1+lag:end);

    r = safe_corr(a, b);

end

function [freq, psd] = simple_periodogram(x, TR)

    x = x(:);
    x = x - mean(x, 'omitnan');
    x = detrend(x);

    n = numel(x);
    Fs = 1 / TR;

    X = fft(x);
    P2 = abs(X / n).^2;

    if mod(n,2) == 0
        P1 = P2(1:n/2+1);
        P1(2:end-1) = 2 * P1(2:end-1);
        freq = Fs * (0:(n/2))' / n;
    else
        P1 = P2(1:(n+1)/2);
        P1(2:end) = 2 * P1(2:end);
        freq = Fs * (0:((n-1)/2))' / n;
    end

    psd = P1(:);

end

function bp = band_power_if_available(freq, psd, band, min_bins)

    lo = band(1);
    hi = band(2);

    if hi <= lo
        bp = NaN;
        return;
    end

    if max(freq) < hi
        bp = NaN;
        return;
    end

    idx = freq >= lo & freq <= hi;

    if nnz(idx) < min_bins
        bp = NaN;
        return;
    end

    bp = sum(psd(idx), 'omitnan');

end

function r = safe_corr(a, b)

    a = a(:);
    b = b(:);

    idx = isfinite(a) & isfinite(b);
    a = a(idx);
    b = b(idx);

    if numel(a) < 3
        r = NaN;
        return;
    end

    a = a - mean(a);
    b = b - mean(b);

    sa = sqrt(sum(a.^2));
    sb = sqrt(sum(b.^2));

    if sa <= eps || sb <= eps
        r = NaN;
        return;
    end

    r = sum(a .* b) / (sa * sb);

end

