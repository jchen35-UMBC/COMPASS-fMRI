function PerturbationResults = run_COMPASS_perturbation_validation( ...
    COMPASS, Catalog, P)
%RUN_COMPASS_PERTURBATION_VALIDATION Controlled component perturbations.
%
% This analysis is isolated from production COMPASS results.  Source ICA
% files, masks, and saved COMPASS results are never modified.

if nargin < 3 || isempty(P)
    P = make_COMPASS_perturbation_config();
end
validate_options(P);

runKey = string(P.RunKey);
key = char(runKey);
if ~isfield(COMPASS,key)
    error('COMPASS:UnknownRun', ...
        'COMPASS does not contain run %s.',runKey);
end
R = COMPASS.(key);
assert_current_COMPASS_schema(R,runKey);
catalogEntry = resolve_catalog_entry(Catalog,runKey);
spatialSpecs = enabled_spatial_specs(P);
spatialComponentIDs = zeros(1,0);
temporalComponentIDs = zeros(1,0);
tissueComponentIDs = zeros(1,0);
if ~isempty(spatialSpecs)
    spatialComponentIDs = select_components( ...
        R,P.Selection.Spatial,"spatial");
end
if P.Temporal.Enabled
    temporalComponentIDs = select_components( ...
        R,P.Selection.Temporal,"temporal");
end
if P.Tissue.Enabled
    tissueComponentIDs = select_components( ...
        R,P.Selection.Tissue,"tissue");
end
componentIDs = unique( ...
    [spatialComponentIDs temporalComponentIDs tissueComponentIDs],'stable');

if P.PrintReport
    fprintf('\n============================================================\n');
    fprintf('COMPASS CONTROLLED PERTURBATION VALIDATION\n');
    fprintf('Run: %s\n',runKey);
    fprintf('Spatial components: %s\n', ...
        format_component_ids(spatialComponentIDs));
    fprintf('Temporal components: %s\n', ...
        format_component_ids(temporalComponentIDs));
    fprintf('Tissue components: %s\n', ...
        format_component_ids(tissueComponentIDs));
    fprintf('Replicates (spatial/temporal/tissue): %d / %d / %d\n', ...
        P.Replicates.Spatial,P.Replicates.Temporal,P.Replicates.Tissue);
    fprintf('============================================================\n');
end

baselineTables = get_baseline_tables(R);
selectedSpatialRows = select_priority_rows( ...
    R.ComponentPriorityTable,spatialComponentIDs);
selectedTemporalRows = select_priority_rows( ...
    R.ComponentPriorityTable,temporalComponentIDs);
selectedTissueRows = select_priority_rows( ...
    R.ComponentPriorityTable,tissueComponentIDs);
selectedRows = select_priority_rows( ...
    R.ComponentPriorityTable,componentIDs);
if P.Temporal.Enabled
    assert_temporal_tier_one_baselines( ...
        selectedTemporalRows,temporalComponentIDs);
end
trialRecords = repmat(empty_trial_record(),0,1);
outputFiles = repmat(empty_output_file_record(),0,1);

% Spatial perturbations and temporal perturbations are deliberately run in
% separate loops.  This prevents either experiment's baseline-selection
% rule from silently changing the other experiment's cohort.
for componentIndex = 1:numel(spatialComponentIDs)
    componentID = spatialComponentIDs(componentIndex);
    spatialMap = double(R.ic_data(:,:,:,componentID));

    for replicate = 1:P.Replicates.Spatial
        if P.PrintReport
            fprintf('\n%s spatial IC %d, replicate %d\n', ...
                runKey,componentID,replicate);
        end
        % Construct one deterministic placement per component/replicate and
        % hold it fixed across all redistribution doses.
        context = make_context(R,componentID,replicate, ...
            P.RandomSeed + 100000, "spatial");

        for spatialSpecIndex = 1:numel(spatialSpecs)
            spatialSpec = spatialSpecs{spatialSpecIndex};
            state = struct();
            spatialRecords = repmat(empty_trial_record(),0,1);
            rawStack = zeros([size(spatialMap), ...
                numel(spatialSpec.Doses)],'single');

            for doseIndex = 1:numel(spatialSpec.Doses)
                spatialDose = spatialSpec.Doses(doseIndex);
                [perturbedMap,metadata,state] = ...
                    apply_COMPASS_perturbation( ...
                    spatialMap,context,spatialSpec,spatialDose,state);

                evaluation = evaluate_COMPASS_perturbed_component( ...
                    R,catalogEntry,componentID,perturbedMap,"spatial", ...
                    VerboseModuleOutput=logical(P.VerboseModuleOutput));

                record = make_trial_record( ...
                    runKey,componentID,replicate,doseIndex, ...
                    spatial_perturbation_label(spatialSpec),"Spatial", ...
                    baselineTables,evaluation,metadata);
                if spatialDose == 0
                    assert_zero_dose(record,"spatial");
                end

                spatialRecords(end+1,1) = record; %#ok<AGROW>
                trialRecords(end+1,1) = record; %#ok<AGROW>
                rawStack(:,:,:,doseIndex) = single(perturbedMap);

                if P.PrintReport
                    fprintf(['  %s dose=%-7.4f tier %d -> %d, ', ...
                        'priority %s\n'],record.Perturbation,spatialDose, ...
                        record.BaselineSpatialTier, ...
                        record.PerturbedSpatialTier,record.PriorityTransition);
                end
            end

            spatialTable = struct2table(spatialRecords);
            spatialTable.NiftiVolume = (1:height(spatialTable))';
            files = save_COMPASS_perturbation_outputs( ...
                R,componentID,replicate,rawStack,spatialTable,P.Output);
            outputFiles(end+1,1) = normalize_output_file_record(files); %#ok<AGROW>
        end
    end
end

for componentIndex = 1:numel(tissueComponentIDs)
    componentID = tissueComponentIDs(componentIndex);
    spatialMap = double(R.ic_data(:,:,:,componentID));

    for replicate = 1:P.Replicates.Tissue
        if P.PrintReport
            fprintf('\n%s tissue IC %d, replicate %d\n', ...
                runKey,componentID,replicate);
        end
        context = make_context(R,componentID,replicate, ...
            P.RandomSeed + 300000,"tissue");
        state = struct();
        tissueRecords = repmat(empty_trial_record(),0,1);
        rawStack = zeros([size(spatialMap), ...
            numel(P.Tissue.RedistributionFractions)],'single');

        for doseIndex = 1:numel(P.Tissue.RedistributionFractions)
            tissueDose = P.Tissue.RedistributionFractions(doseIndex);
            [perturbedMap,metadata,state] = ...
                apply_COMPASS_perturbation( ...
                spatialMap,context,P.Tissue,tissueDose,state);

            evaluation = evaluate_COMPASS_perturbed_component( ...
                R,catalogEntry,componentID,perturbedMap,"spatial", ...
                VerboseModuleOutput=logical(P.VerboseModuleOutput));

            record = make_trial_record( ...
                runKey,componentID,replicate,doseIndex, ...
                "TissueBroadRedistribution","Tissue", ...
                baselineTables,evaluation,metadata);
            if tissueDose == 0
                assert_zero_dose(record,"tissue");
            end
            tissueRecords(end+1,1) = record; %#ok<AGROW>
            trialRecords(end+1,1) = record; %#ok<AGROW>
            rawStack(:,:,:,doseIndex) = single(perturbedMap);

            if P.PrintReport
                fprintf(['  tissue redistribution=%-5.2f tier %d -> %d, ', ...
                    'spatial tier %d -> %d, priority %s\n'], ...
                    tissueDose,record.BaselineTissueTier, ...
                    record.PerturbedTissueTier,record.BaselineSpatialTier, ...
                    record.PerturbedSpatialTier,record.PriorityTransition);
            end
        end

        tissueTable = struct2table(tissueRecords);
        tissueTable.NiftiVolume = (1:height(tissueTable))';
        files = save_COMPASS_perturbation_outputs( ...
            R,componentID,replicate,rawStack,tissueTable,P.Output);
        outputFiles(end+1,1) = normalize_output_file_record(files); %#ok<AGROW>
    end
end

for componentIndex = 1:numel(temporalComponentIDs)
    componentID = temporalComponentIDs(componentIndex);
    temporalCourse = get_time_course(R,componentID);

    for replicate = 1:P.Replicates.Temporal
        if P.PrintReport
            fprintf('\n%s temporal IC %d, replicate %d\n', ...
                runKey,componentID,replicate);
        end
        context = make_temporal_context( ...
            componentID,replicate,P.RandomSeed + 200000);
        state = struct();
        temporalRecords = repmat(empty_trial_record(),0,1);
        temporalStack = zeros(numel(temporalCourse), ...
            numel(P.Temporal.AmplitudesSD));

        for doseIndex = 1:numel(P.Temporal.AmplitudesSD)
            amplitudeSD = P.Temporal.AmplitudesSD(doseIndex);
            [perturbedCourse,metadata,state] = ...
                apply_COMPASS_perturbation( ...
                temporalCourse,context,P.Temporal,amplitudeSD,state);

            evaluation = evaluate_COMPASS_perturbed_component( ...
                R,catalogEntry,componentID,perturbedCourse,"temporal", ...
                VerboseModuleOutput=logical(P.VerboseModuleOutput));

            record = make_trial_record( ...
                runKey,componentID,replicate,doseIndex, ...
                "TemporalAdditiveOutlier","Temporal", ...
                baselineTables,evaluation,metadata);
            if amplitudeSD == 0
                assert_zero_dose(record,"temporal");
            end
            temporalRecords(end+1,1) = record; %#ok<AGROW>
            trialRecords(end+1,1) = record; %#ok<AGROW>
            temporalStack(:,doseIndex) = perturbedCourse;

            if P.PrintReport
                fprintf(['  temporal amplitude=%-5.2f SD tier %d -> %d, ', ...
                    'priority %s\n'],amplitudeSD, ...
                    record.BaselineTemporalTier, ...
                    record.PerturbedTemporalTier, ...
                    record.PriorityTransition);
            end
        end

        temporalTable = struct2table(temporalRecords);
        files = save_COMPASS_temporal_perturbation_outputs( ...
            R,componentID,replicate,temporalStack,temporalTable, ...
            state,P.Output);
        outputFiles(end+1,1) = normalize_output_file_record(files); %#ok<AGROW>
    end
end

TrialTable = struct2table(trialRecords);
TrialTable = sortrows(TrialTable, ...
    {'IC','Replicate','Perturbation','DoseIndex'});

PerturbationResults = struct();
PerturbationResults.SchemaVersion = P.SchemaVersion;
PerturbationResults.RunKey = runKey;
PerturbationResults.ComponentIDs = componentIDs(:)';
PerturbationResults.SpatialComponentIDs = spatialComponentIDs(:)';
PerturbationResults.TemporalComponentIDs = temporalComponentIDs(:)';
PerturbationResults.TissueComponentIDs = tissueComponentIDs(:)';
PerturbationResults.SelectedComponents = selectedRows;
PerturbationResults.SelectedSpatialComponents = selectedSpatialRows;
PerturbationResults.SelectedTemporalComponents = selectedTemporalRows;
PerturbationResults.SelectedTissueComponents = selectedTissueRows;
PerturbationResults.Options = P;
PerturbationResults.TrialTable = TrialTable;
PerturbationResults.OutputFiles = outputFiles;
PerturbationResults.SourceResultFile = fullfile( ...
    string(catalogEntry.out_dir),runKey + "_COMPASS_results.mat");

save_primary_outputs(PerturbationResults,P.Output);

if P.PrintReport
    fprintf('\nZero-dose equivalence: PASS\n');
    fprintf('Saved perturbation analysis to: %s\n',P.Output.SaveDirectory);
end
end

function assert_current_COMPASS_schema(R,runKey)
reference = make_COMPASS_reference_config();
saved = "missing schema";
if isfield(R,'COMPASSConfigSchemaVersion') && ...
        strlength(string(R.COMPASSConfigSchemaVersion)) > 0
    saved = string(R.COMPASSConfigSchemaVersion);
elseif isfield(R,'COMPASSConfig') && isstruct(R.COMPASSConfig) && ...
        isfield(R.COMPASSConfig,'SchemaVersion')
    saved = string(R.COMPASSConfig.SchemaVersion);
end
if saved ~= string(reference.SchemaVersion)
    error('COMPASS:OutdatedPerturbationBaseline', ...
        ['%s uses %s, but controlled perturbation requires %s. ', ...
         'Run Driver section 1 to regenerate the primary result first.'], ...
        runKey,saved,reference.SchemaVersion);
end
end

function validate_options(P)
required = {'RunKey','Selection','RandomSeed','Replicates', ...
    'SpatialRedistribution','Temporal','Tissue','Output'};
missing = required(~isfield(P,required));
if ~isempty(missing)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Missing perturbation options: %s',strjoin(missing,', '));
end
replicateFields = {'Spatial','Temporal','Tissue'};
if ~isstruct(P.Replicates) || ...
        ~all(isfield(P.Replicates,replicateFields))
    error('COMPASS:InvalidPerturbationOptions', ...
        'Replicates must specify Spatial, Temporal, and Tissue counts.');
end
for k = 1:numel(replicateFields)
    value = P.Replicates.(replicateFields{k});
    if ~isscalar(value) || value < 1 || value ~= round(value)
        error('COMPASS:InvalidPerturbationOptions', ...
            '%s replicate count must be a positive integer.', ...
            replicateFields{k});
    end
end
selectionNames = {'Spatial','Temporal','Tissue'};
missingSelection = selectionNames(~isfield(P.Selection,selectionNames));
if ~isempty(missingSelection)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Missing selection options: %s',strjoin(missingSelection,', '));
end
validate_selection_spec(P.Selection.Spatial,"Spatial");
validate_selection_spec(P.Selection.Temporal,"Temporal");
validate_selection_spec(P.Selection.Tissue,"Tissue");
validate_spatial_spec(P.SpatialRedistribution);
validate_tissue_spec(P.Tissue);
if ~P.SpatialRedistribution.Enabled && ...
        ~P.Temporal.Enabled && ~P.Tissue.Enabled
    error('COMPASS:InvalidPerturbationOptions', ...
        'At least one perturbation family must be enabled.');
end

if P.Temporal.Enabled
    temporalRequired = {'AmplitudesSD','SpikeFraction', ...
        'MinimumSpikeSeparation'};
    missingTemporal = temporalRequired( ...
        ~isfield(P.Temporal,temporalRequired));
    if ~isempty(missingTemporal)
        error('COMPASS:InvalidPerturbationOptions', ...
            'Missing temporal options: %s', ...
            strjoin(missingTemporal,', '));
    end
    doses = double(P.Temporal.AmplitudesSD(:));
    if isempty(doses) || doses(1) ~= 0 || ...
            any(~isfinite(doses)) || any(doses < 0) || ...
            any(diff(doses) < 0)
        error('COMPASS:InvalidPerturbationOptions', ...
            ['Temporal AmplitudesSD must begin with zero and be ', ...
             'finite, nonnegative, and nondecreasing.']);
    end
    if ~isscalar(P.Temporal.SpikeFraction) || ...
            ~isfinite(P.Temporal.SpikeFraction) || ...
            P.Temporal.SpikeFraction <= 0 || P.Temporal.SpikeFraction >= 1
        error('COMPASS:InvalidPerturbationOptions', ...
            'Temporal SpikeFraction must be strictly between zero and one.');
    end
    if ~isscalar(P.Temporal.MinimumSpikeSeparation) || ...
            P.Temporal.MinimumSpikeSeparation < 1 || ...
            P.Temporal.MinimumSpikeSeparation ~= ...
            round(P.Temporal.MinimumSpikeSeparation)
        error('COMPASS:InvalidPerturbationOptions', ...
            'Temporal MinimumSpikeSeparation must be a positive integer.');
    end
end
outputRequired = {'SaveMAT','SaveCSV','SaveSpatialTrajectoryNifti', ...
    'SaveZScoredTrajectoryNifti','SaveIndividualSpatialNiftis', ...
    'SaveFullRunNiftis','SaveTemporalTrajectoryMAT', ...
    'SaveTemporalTrajectoryCSV','VerifyNiftiRoundTrip', ...
    'ForceOverwrite','SaveDirectory'};
missingOutput = outputRequired(~isfield(P.Output,outputRequired));
if ~isempty(missingOutput)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Missing output options: %s',strjoin(missingOutput,', '));
end
end

function validate_tissue_spec(spec)
if ~spec.Enabled
    return
end
required = {'Name','RedistributionFractions','DoseLabel'};
missing = required(~isfield(spec,required));
if ~isempty(missing)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Missing tissue perturbation options: %s',strjoin(missing,', '));
end
doses = double(spec.RedistributionFractions(:));
if isempty(doses) || doses(1) ~= 0 || any(~isfinite(doses)) || ...
        any(doses < 0) || any(doses > 1) || any(diff(doses) < 0)
    error('COMPASS:InvalidPerturbationOptions', ...
        ['Tissue redistribution fractions must begin with zero and ', ...
         'be finite, nonnegative, nondecreasing, and at most one.']);
end
end

function validate_selection_spec(spec,label)
required = {'ComponentIDs','PriorityClasses','RequireTissueTierMax', ...
    'RequireSpatialTierMax', ...
    'RequireTemporalTierMax','MaxComponents'};
missing = required(~isfield(spec,required));
if ~isempty(missing)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Missing %s selection options: %s',label,strjoin(missing,', '));
end
if isempty(spec.ComponentIDs) && isempty(spec.PriorityClasses)
    error('COMPASS:InvalidComponentSelection', ...
        '%s selection requires ComponentIDs or PriorityClasses.',label);
end
tierLimits = [double(spec.RequireTissueTierMax), ...
    double(spec.RequireSpatialTierMax), ...
    double(spec.RequireTemporalTierMax)];
if any(isnan(tierLimits)) || any(tierLimits < 1) || ...
        any((isfinite(tierLimits)) & (tierLimits ~= round(tierLimits)))
    error('COMPASS:InvalidComponentSelection', ...
        '%s tier limits must be positive integers or Inf.',label);
end
maxComponents = double(spec.MaxComponents);
if ~isscalar(maxComponents) || isnan(maxComponents) || ...
        maxComponents < 1 || ...
        (isfinite(maxComponents) && maxComponents ~= round(maxComponents))
    error('COMPASS:InvalidComponentSelection', ...
        '%s MaxComponents must be a positive integer or Inf.',label);
end
end

function validate_spatial_spec(spec)
if ~spec.Enabled
    return
end
required = {'NumFragments','FWHMmm','ExclusionRadiusMM', ...
    'MinimumCenterDistanceMM','GaussianTruncationSigma', ...
    'CortexProbabilityThreshold','CoreZThreshold','Doses','Mode'};
missing = required(~isfield(spec,required));
if ~isempty(missing)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Missing spatial perturbation options: %s',strjoin(missing,', '));
end
if ~isscalar(spec.NumFragments) || spec.NumFragments < 1 || ...
        spec.NumFragments ~= round(spec.NumFragments)
    error('COMPASS:InvalidPerturbationOptions', ...
        'NumFragments must be a positive integer.');
end
positiveFields = {'FWHMmm','MinimumCenterDistanceMM', ...
    'GaussianTruncationSigma'};
for fieldIndex = 1:numel(positiveFields)
    value = double(spec.(positiveFields{fieldIndex}));
    if ~isscalar(value) || ~isfinite(value) || value <= 0
        error('COMPASS:InvalidPerturbationOptions', ...
            '%s must be a finite positive scalar.', ...
            positiveFields{fieldIndex});
    end
end
exclusionRadius = double(spec.ExclusionRadiusMM);
if ~isscalar(exclusionRadius) || ~isfinite(exclusionRadius) || ...
        exclusionRadius < 0
    error('COMPASS:InvalidPerturbationOptions', ...
        'ExclusionRadiusMM must be a finite nonnegative scalar.');
end
doses = double(spec.Doses(:));
if isempty(doses) || doses(1) ~= 0 || ...
        any(~isfinite(doses)) || any(doses < 0) || ...
        any(diff(doses) < 0)
    error('COMPASS:InvalidPerturbationOptions', ...
        ['Spatial doses must begin with zero and be finite, ', ...
         'nonnegative, and nondecreasing.']);
end
if string(spec.Mode) ~= "redistribution"
    error('COMPASS:InvalidPerturbationOptions', ...
        'The reported spatial perturbation mode must be redistribution.');
end
if any(doses > 1)
    error('COMPASS:InvalidPerturbationOptions', ...
        'Redistribution doses must lie between zero and one.');
end
end

function specs = enabled_spatial_specs(P)
specs = cell(0,1);
if P.SpatialRedistribution.Enabled
    specs{end+1,1} = P.SpatialRedistribution;
end
end

function label = spatial_perturbation_label(~)
label = "SpatialGaussianRedistribution";
end

function entry = resolve_catalog_entry(Catalog,runKey)
if ~isstruct(Catalog) || isempty(Catalog)
    error('COMPASS:InvalidCatalog', ...
        'Catalog must be a nonempty structure array.');
end
prefixes = strings(numel(Catalog),1);
for k = 1:numel(Catalog)
    prefixes(k) = string(Catalog(k).ResultsPrefix);
end
idx = find(prefixes == runKey);
if numel(idx) ~= 1
    error('COMPASS:CatalogRunNotUnique', ...
        'Expected one catalog entry for %s; found %d.',runKey,numel(idx));
end
entry = Catalog(idx);
end

function componentIDs = select_components(R,selection,label)
nComponents = size(R.ic_data,4);
if ~isempty(selection.ComponentIDs)
    componentIDs = unique(double(selection.ComponentIDs(:)'),'stable');
    if any(~isfinite(componentIDs)) || any(componentIDs < 1) || ...
            any(componentIDs > nComponents) || ...
            any(componentIDs ~= round(componentIDs))
        error('COMPASS:InvalidComponentSelection', ...
            ['%s ComponentIDs must be unique integer indices from ', ...
             '1 to %d.'],label,nComponents);
    end
    return
end

T = R.ComponentPriorityTable;
codes = priority_code(string(T.PriorityClass));
wantedCodes = upper(string(selection.PriorityClasses(:)));
keep = ismember(codes,wantedCodes);

if isfinite(selection.RequireTissueTierMax)
    keep = keep & ...
        double(T.TissueTier) <= selection.RequireTissueTierMax;
end
if isfinite(selection.RequireSpatialTierMax)
    keep = keep & ...
        double(T.SpatialTier) <= selection.RequireSpatialTierMax;
end
if isfinite(selection.RequireTemporalTierMax)
    keep = keep & ...
        double(T.TemporalTier) <= selection.RequireTemporalTierMax;
end

candidates = sort(double(T.IC(keep)));
if isempty(candidates)
    error('COMPASS:NoPerturbationCandidates', ...
        ['No components satisfy the requested %s automatic-selection ', ...
         'rules.'],label);
end

maxComponents = double(selection.MaxComponents);
if isfinite(maxComponents)
    candidates = candidates(1:min(maxComponents,numel(candidates)));
end
componentIDs = candidates(:)';
end

function textValue = format_component_ids(componentIDs)
if isempty(componentIDs)
    textValue = "disabled";
else
    textValue = strjoin(string(componentIDs),', ');
end
end

function context = make_context(R,componentID,replicate,seedBase,kind)
context = struct();
context.FuncMask = logical(R.func_mask);
context.ComponentID = componentID;
context.Replicate = replicate;
kindOffset = 0;
if kind == "temporal"; kindOffset = 50000; end
context.RandomSeed = double(seedBase) + ...
    double(componentID)*100 + double(replicate) + kindOffset;

if isfield(R,'TissueEval') && isfield(R.TissueEval,'Masks')
    context.SignalMask = logical( ...
        R.TissueEval.Masks.Union.SignalBinary);
    context.ArtifactMask = logical( ...
        R.TissueEval.Masks.Union.ArtifactBinary);
    context.SignalProb = double( ...
        R.TissueEval.Masks.Union.SignalProb);
    context.ArtifactProb = double( ...
        R.TissueEval.Masks.Union.ArtifactProb);
    labels = string(R.TissueEval.Masks.Labels(:));
    gmIndex = find(labels == "GM");
    if numel(gmIndex) ~= 1
        error('COMPASS:MissingGrayMatterMask', ...
            'Expected exactly one saved CICADA GM mask; found %d.', ...
            numel(gmIndex));
    end
    context.GMMask = logical( ...
        R.TissueEval.Masks.Binary(:,:,:,gmIndex));
else
    error('COMPASS:MissingTissueMasks', ...
        'Saved result does not contain reusable tissue masks.');
end


if isfield(R,'AnatomicalEval') && ...
        isfield(R.AnatomicalEval,'AtlasFiles') && ...
        isfield(R.AnatomicalEval.AtlasFiles,'HO_cort_prob')
    cortexFile = string(R.AnatomicalEval.AtlasFiles.HO_cort_prob);
else
    error('COMPASS:MissingCorticalAtlas', ...
        'Saved result does not identify its cortical probability atlas.');
end
if ~isfile(cortexFile)
    error('COMPASS:MissingCorticalAtlas', ...
        'Cortical probability atlas not found: %s',cortexFile);
end
cortex4d = single(niftiread(cortexFile));
if max(cortex4d,[],'all','omitnan') > 1.5
    cortex4d = cortex4d ./ single(100);
end
cortex4d(~isfinite(cortex4d) | cortex4d < 0) = 0;
cortex4d(cortex4d > 1) = 1;
if ndims(cortex4d) == 4
    context.CortexProb = min(sum(cortex4d,4,'native'),single(1));
else
    context.CortexProb = min(cortex4d,single(1));
end
if ~isequal(size(context.CortexProb),size(context.FuncMask))
    error('COMPASS:CorticalAtlasGeometryMismatch', ...
        ['Cortical atlas dimensions [%s] differ from the functional ', ...
         'mask dimensions [%s].'], ...
        num2str(size(context.CortexProb)), ...
        num2str(size(context.FuncMask)));
end

pd = double(R.ComponentNiftiInfo.PixelDimensions(:)');
if numel(pd) < 3
    error('COMPASS:MissingVoxelDimensions', ...
        'Component NIfTI metadata lacks three voxel dimensions.');
end
context.VoxelSizeMM = pd(1:3);
context.Affine = double(R.ComponentNiftiInfo.Transform.T);
end

function context = make_temporal_context(componentID,replicate,seedBase)
% Temporal outliers need only a deterministic seed.  Avoid loading the
% spatial atlas and masks for every temporal replicate.
context = struct();
context.ComponentID = componentID;
context.Replicate = replicate;
context.RandomSeed = double(seedBase) + ...
    double(componentID)*100 + double(replicate) + 50000;
end

function tables = get_baseline_tables(R)
tables = struct();
tables.Tissue = fetch_table(R,'T_tissue',{'TissueEval','Tables','TissueTier'});
tables.Spatial = fetch_table(R,'T_spatial',{'SpatialEval','Tables','SpatialTier'});
tables.Temporal = fetch_table(R,'T_temporal',{'TemporalEval','Tables','TemporalTier'});
tables.Anatomy = fetch_table(R,'T_anatomy',{'AnatomicalEval','Tables','Anatomy'});
tables.Priority = R.ComponentPriorityTable;
end

function T = fetch_table(S,directField,path)
if isfield(S,directField) && istable(S.(directField))
    T = S.(directField);
    return
end
value = S;
for k = 1:numel(path)
    value = value.(path{k});
end
T = value;
end

function y = get_time_course(R,componentID)
if isfield(R,'TemporalEval') && isfield(R.TemporalEval,'TimeCourses')
    Y = double(R.TemporalEval.TimeCourses);
else
    error('COMPASS:MissingTimeCourses', ...
        'Saved result does not contain TemporalEval.TimeCourses.');
end
if componentID > size(Y,2)
    error('COMPASS:TemporalComponentMissing', ...
        'Time-course matrix has only %d components.',size(Y,2));
end
y = Y(:,componentID);
end

function record = make_trial_record( ...
    runKey,componentID,replicate,doseIndex,perturbation,targetPillar, ...
    baselineTables,evaluation,metadata)

baseTissue = row_for_ic(baselineTables.Tissue,componentID);
baseSpatial = row_for_ic(baselineTables.Spatial,componentID);
baseTemporal = row_for_ic(baselineTables.Temporal,componentID);
baseAnatomy = row_for_ic(baselineTables.Anatomy,componentID);
basePriority = row_for_ic(baselineTables.Priority,componentID);

record = empty_trial_record();
record.RunKey = runKey;
record.IC = componentID;
record.Replicate = replicate;
record.Perturbation = perturbation;
record.TargetPillar = targetPillar;
record.DoseIndex = doseIndex;

if isfield(metadata,'RequestedRedistributionFraction')
    record.SpatialDose = metadata.SpatialDose;
    record.SpatialDoseLabel = metadata.SpatialDoseLabel;
    record.RequestedRedistributionFraction = ...
        metadata.RequestedRedistributionFraction;
    record.RealizedRedistributionFraction = ...
        metadata.RealizedRedistributionFraction;
    record.SourceCoreEnergyFractionOfMap = ...
        metadata.SourceCoreEnergyFractionOfMap;
    record.RealizedGlobalRedistributionFraction = ...
        metadata.RealizedGlobalRedistributionFraction;
    record.CoreDefinition = metadata.CoreDefinition;
    record.NumFragments = metadata.NumFragments;
    record.FWHMmm = metadata.FWHMmm;
    record.ExclusionRadiusMM = metadata.ExclusionRadiusMM;
    record.MinimumCenterDistanceMM = ...
        metadata.MinimumCenterDistanceMM;
    record.GaussianTruncationSigma = ...
        metadata.GaussianTruncationSigma;
    record.EqualizeFragmentEnergy = ...
        metadata.EqualizeFragmentEnergy;
    record.SpatialMode = metadata.Mode;
    record.EligibleMaskMode = metadata.EligibleMaskMode;
    record.CortexProbabilityThreshold = ...
        metadata.CortexProbabilityThreshold;
    record.EligibleVoxelCount = metadata.EligibleVoxelCount;
    record.CoreVoxelCount = metadata.CoreVoxelCount;
end
if isfield(metadata,'RequestedAmplitudeSD')
    record.SpikeAmplitudeSD = metadata.RequestedAmplitudeSD;
    record.SpikeFraction = metadata.SpikeFraction;
    record.NumSpikes = metadata.NumSpikes;
    record.SpikeSignMode = metadata.SpikeSignMode;
end
if isfield(metadata,'RequestedSignalMassFraction')
    record.TissueDose = metadata.TissueDose;
    record.TissueDoseLabel = metadata.TissueDoseLabel;
    % Preserve compatibility with the existing spatial-NIfTI exporter.
    record.SpatialDose = metadata.TissueDose;
    record.SpatialDoseLabel = metadata.TissueDoseLabel;
    record.RequestedSignalMassFraction = ...
        metadata.RequestedSignalMassFraction;
    record.RealizedSignalMassFraction = ...
        metadata.RealizedSignalMassFraction;
    record.BaselineDonorMass = metadata.BaselineDonorMass;
    record.RemovedSignalMass = metadata.RemovedSignalMass;
    record.AddedArtifactMass = metadata.AddedArtifactMass;
    record.PreNormalizationMassBalanceError = ...
        metadata.PreNormalizationMassBalanceError;
    record.DonorVoxelCount = metadata.DonorVoxelCount;
    record.RecipientVoxelCount = metadata.RecipientVoxelCount;
    record.DonorMaskMode = metadata.DonorMaskMode;
    record.RecipientMaskMode = metadata.RecipientMaskMode;
    record.UseProbabilityRecipientWeights = ...
        metadata.UseProbabilityRecipientWeights;
    record.PreserveCenteredL2 = metadata.PreserveCenteredL2;
    record.TissueEvaluationMode = metadata.EvaluationMode;
end
record.RandomSeed = metadata.RandomSeed;

record.BaselinePriority = priority_code(string(basePriority.PriorityClass));
record.PerturbedPriority = priority_code( ...
    string(evaluation.PriorityRow.PriorityClass));
record.PriorityTransition = ...
    record.BaselinePriority + " -> " + record.PerturbedPriority;

record.BaselineTissueTier = get_number(baseTissue,'TissueTier');
record.PerturbedTissueTier = get_number(evaluation.TissueRow,'TissueTier');
record.BaselineSpatialTier = get_number(baseSpatial,'SpatialTier');
record.PerturbedSpatialTier = get_number(evaluation.SpatialRow,'SpatialTier');
record.BaselineTemporalTier = get_number(baseTemporal,'TemporalTier');
record.PerturbedTemporalTier = get_number(evaluation.TemporalRow,'TemporalTier');

record.BaselineAnatomicalRegion = get_text( ...
    baseAnatomy,'DominantAnatomicalRegion');
record.PerturbedAnatomicalRegion = get_text( ...
    evaluation.AnatomyRow,'DominantAnatomicalRegion');
record.AnatomyChanged = ...
    record.BaselineAnatomicalRegion ~= record.PerturbedAnatomicalRegion;

record.TargetTierChanged = ...
    (targetPillar == "Tissue" && ...
     record.BaselineTissueTier ~= record.PerturbedTissueTier) || ...
    (targetPillar == "Spatial" && ...
     record.BaselineSpatialTier ~= record.PerturbedSpatialTier) || ...
    (targetPillar == "Temporal" && ...
     record.BaselineTemporalTier ~= record.PerturbedTemporalTier);
record.NonTargetTierChanged = ...
    (targetPillar ~= "Spatial" && ...
     record.BaselineSpatialTier ~= record.PerturbedSpatialTier) || ...
    (targetPillar ~= "Temporal" && ...
     record.BaselineTemporalTier ~= record.PerturbedTemporalTier) || ...
    (targetPillar ~= "Tissue" && ...
     record.BaselineTissueTier ~= record.PerturbedTissueTier);

record.SignalEnergy = get_number(evaluation.TissueRow,'SignalEnergy');
record.ArtifactEnergy = get_number(evaluation.TissueRow,'ArtifactEnergy');
record.SignalActivation = get_number( ...
    evaluation.TissueRow,'SignalActivation');
record.ArtifactActivation = get_number( ...
    evaluation.TissueRow,'ArtifactActivation');
record.EnergySignalFrac = get_number( ...
    evaluation.TissueRow,'EnergySignalFrac');
record.ActivationSignalFrac = get_number( ...
    evaluation.TissueRow,'ActivationSignalFrac');
record.ArtifactEnergyFrac = get_number( ...
    evaluation.TissueRow,'ArtifactEnergyFrac');
record.ArtifactActivationFrac = get_number( ...
    evaluation.TissueRow,'ArtifactActivationFrac');
record.HardArtifactTissue = get_number( ...
    evaluation.TissueRow,'HardArtifactTissue') == 1;

record.NumClusters = get_number(evaluation.SpatialRow,'NumClusters');
record.EffectiveClusterCount = get_number( ...
    evaluation.SpatialRow,'EffectiveClusterCount');
record.MaterialClusterCount = get_number( ...
    evaluation.SpatialRow,'MaterialClusterCount');
record.DistributedFragmentConcern = get_number( ...
    evaluation.SpatialRow,'DistributedFragmentConcern') == 1;
record.SevereDistributedFragmentConcern = get_number( ...
    evaluation.SpatialRow,'SevereDistributedFragmentConcern') == 1;
record.LargestClusterMassFrac = get_number( ...
    evaluation.SpatialRow,'LargestClusterMassFrac');
record.Top2MassFrac = get_number(evaluation.SpatialRow,'Top2MassFrac');
record.SmallClusterVoxelFrac = get_number( ...
    evaluation.SpatialRow,'SmallClusterVoxelFrac');
record.SmallClusterMassFrac = get_number( ...
    evaluation.SpatialRow,'SmallClusterMassFrac');

record.TemporalExcessKurtosis = get_number( ...
    evaluation.TemporalRow,'TemporalExcessKurtosis');
record.SpikeFrac_Z3 = get_number(evaluation.TemporalRow,'SpikeFrac_Z3');
record.SpikeFrac_Z4 = get_number(evaluation.TemporalRow,'SpikeFrac_Z4');
record.MaxAbsTemporalZ = get_number( ...
    evaluation.TemporalRow,'MaxAbsTemporalZ');
record.DerivativeSpikeFrac_Z3 = get_number( ...
    evaluation.TemporalRow,'DerivativeSpikeFrac_Z3');
record.DerivativeSpikeFrac_Z4 = get_number( ...
    evaluation.TemporalRow,'DerivativeSpikeFrac_Z4');
record.MaxAbsDerivativeZ = get_number( ...
    evaluation.TemporalRow,'MaxAbsDerivativeZ');
record.TemporalConcernCount = get_number( ...
    evaluation.TemporalRow,'ConcernCount');
end

function assert_zero_dose(record,kind)
same = ...
    record.BaselinePriority == record.PerturbedPriority && ...
    record.BaselineTissueTier == record.PerturbedTissueTier && ...
    record.BaselineSpatialTier == record.PerturbedSpatialTier && ...
    record.BaselineTemporalTier == record.PerturbedTemporalTier && ...
    record.BaselineAnatomicalRegion == record.PerturbedAnatomicalRegion;
if ~same
    error('COMPASS:PerturbationZeroDoseMismatch', ...
        ['Zero-dose %s evaluation did not reproduce the saved baseline ', ...
         'for %s IC %d.'],kind,record.RunKey,record.IC);
end
end

function T = row_for_ic(T,componentID)
idx = find(double(T.IC) == componentID);
if numel(idx) ~= 1
    error('COMPASS:ComponentRowNotUnique', ...
        'Expected one row for IC %d; found %d.',componentID,numel(idx));
end
T = T(idx,:);
end

function value = get_number(T,name)
if ismember(name,T.Properties.VariableNames)
    value = double(T.(name)(1));
else
    value = NaN;
end
end

function value = get_text(T,name)
if ismember(name,T.Properties.VariableNames)
    value = string(T.(name)(1));
else
    value = "";
end
end

function code = priority_code(value)
value = string(value);
code = upper(extractBefore(value + ":",":"));
end

function T = select_priority_rows(T,componentIDs)
keep = ismember(double(T.IC),componentIDs);
T = sortrows(T(keep,:),'IC');
end

function assert_temporal_tier_one_baselines(T,componentIDs)
if isempty(componentIDs)
    error('COMPASS:NoTemporalPerturbationCandidates', ...
        'Temporal perturbation is enabled but selected no components.');
end
if height(T) ~= numel(componentIDs)
    error('COMPASS:TemporalBaselineSelectionMismatch', ...
        ['Selected %d temporal component IDs but recovered %d priority ', ...
         'rows.'],numel(componentIDs),height(T));
end
bad = double(T.TemporalTier) ~= 1;
if any(bad)
    error('COMPASS:TemporalBaselineNotTierOne', ...
        ['Temporal perturbation requires Tier-1 baselines. The following ', ...
         'components are not Tier 1: %s'], ...
        strjoin(string(T.IC(bad)),', '));
end
end

function record = empty_trial_record()
record = struct( ...
    'RunKey',"",'IC',NaN,'Replicate',NaN, ...
    'Perturbation',"",'TargetPillar',"",'DoseIndex',NaN, ...
    'SpatialDose',NaN,'SpatialDoseLabel',"",'SpatialMode',"", ...
    'TissueDose',NaN,'TissueDoseLabel',"", ...
    'RequestedSignalMassFraction',NaN, ...
    'RealizedSignalMassFraction',NaN, ...
    'BaselineDonorMass',NaN,'RemovedSignalMass',NaN, ...
    'AddedArtifactMass',NaN,'PreNormalizationMassBalanceError',NaN, ...
    'DonorVoxelCount',NaN,'RecipientVoxelCount',NaN, ...
    'DonorMaskMode',"",'RecipientMaskMode',"", ...
    'UseProbabilityRecipientWeights',false, ...
    'PreserveCenteredL2',false,'TissueEvaluationMode',"", ...
    'RequestedRedistributionFraction',NaN, ...
    'RealizedRedistributionFraction',NaN, ...
    'SourceCoreEnergyFractionOfMap',NaN, ...
    'RealizedGlobalRedistributionFraction',NaN, ...
    'CoreDefinition',"", ...
    'NumFragments',NaN,'FWHMmm',NaN, ...
    'ExclusionRadiusMM',NaN,'MinimumCenterDistanceMM',NaN, ...
    'GaussianTruncationSigma',NaN, ...
    'EqualizeFragmentEnergy',false, ...
    'EligibleMaskMode',"",'CortexProbabilityThreshold',NaN, ...
    'EligibleVoxelCount',NaN,'CoreVoxelCount',NaN, ...
    'SpikeAmplitudeSD',NaN,'SpikeFraction',NaN,'NumSpikes',NaN, ...
    'SpikeSignMode',"", ...
    'RandomSeed',NaN, ...
    'BaselinePriority',"",'PerturbedPriority',"", ...
    'PriorityTransition',"", ...
    'BaselineTissueTier',NaN,'PerturbedTissueTier',NaN, ...
    'BaselineSpatialTier',NaN,'PerturbedSpatialTier',NaN, ...
    'BaselineTemporalTier',NaN,'PerturbedTemporalTier',NaN, ...
    'BaselineAnatomicalRegion',"",'PerturbedAnatomicalRegion',"", ...
    'AnatomyChanged',false,'TargetTierChanged',false, ...
    'NonTargetTierChanged',false, ...
    'SignalEnergy',NaN,'ArtifactEnergy',NaN, ...
    'SignalActivation',NaN,'ArtifactActivation',NaN, ...
    'EnergySignalFrac',NaN,'ActivationSignalFrac',NaN, ...
    'ArtifactEnergyFrac',NaN,'ArtifactActivationFrac',NaN, ...
    'HardArtifactTissue',false, ...
    'NumClusters',NaN,'EffectiveClusterCount',NaN, ...
    'MaterialClusterCount',NaN, ...
    'DistributedFragmentConcern',false, ...
    'SevereDistributedFragmentConcern',false, ...
    'LargestClusterMassFrac',NaN, ...
    'Top2MassFrac',NaN,'SmallClusterVoxelFrac',NaN, ...
    'SmallClusterMassFrac',NaN, ...
    'TemporalExcessKurtosis',NaN,'SpikeFrac_Z3',NaN, ...
    'SpikeFrac_Z4',NaN,'MaxAbsTemporalZ',NaN, ...
    'DerivativeSpikeFrac_Z3',NaN,'DerivativeSpikeFrac_Z4',NaN, ...
    'MaxAbsDerivativeZ',NaN,'TemporalConcernCount',NaN);
end

function record = empty_output_file_record()
record = struct('RunKey',"",'IC',NaN,'Replicate',NaN, ...
    'Perturbation',"", ...
    'RawTrajectoryNifti',"",'ZScoredTrajectoryNifti',"", ...
    'TemporalTrajectoryMAT',"",'TemporalTrajectoryCSV',"", ...
    'IndexCSV',"",'MetadataMAT',"", ...
    'IndividualNiftis',strings(0,1),'FullRunNiftis',strings(0,1));
end

function record = normalize_output_file_record(files)
record = empty_output_file_record();
names = fieldnames(record);
for k = 1:numel(names)
    if isfield(files,names{k})
        record.(names{k}) = files.(names{k});
    end
end
end

function save_primary_outputs(results,options)
runDirectory = fullfile(string(options.SaveDirectory),results.RunKey);
if ~isfolder(runDirectory)
    mkdir(runDirectory);
end
stem = results.RunKey + "_COMPASS_perturbation_validation";

if options.SaveCSV
    trialFile = fullfile(runDirectory,stem + "_trials.csv");
    candidateFile = fullfile(runDirectory,stem + "_selected_components.csv");
    spatialCandidateFile = fullfile(runDirectory, ...
        stem + "_selected_spatial_components.csv");
    temporalCandidateFile = fullfile(runDirectory, ...
        stem + "_selected_temporal_components.csv");
    tissueCandidateFile = fullfile(runDirectory, ...
        stem + "_selected_tissue_components.csv");
    write_table_safe(results.TrialTable,trialFile,options.ForceOverwrite);
    write_table_safe(results.SelectedComponents,candidateFile, ...
        options.ForceOverwrite);
    write_table_safe(results.SelectedSpatialComponents, ...
        spatialCandidateFile,options.ForceOverwrite);
    write_table_safe(results.SelectedTemporalComponents, ...
        temporalCandidateFile,options.ForceOverwrite);
    write_table_safe(results.SelectedTissueComponents, ...
        tissueCandidateFile,options.ForceOverwrite);
end

if options.SaveMAT
    matFile = fullfile(runDirectory,stem + ".mat");
    if isfile(matFile) && ~options.ForceOverwrite
        error('COMPASS:OutputExists', ...
            'Refusing to overwrite existing result: %s',matFile);
    end
    PerturbationResults = results;
    save(matFile,'PerturbationResults','-v7.3');
end
end

function write_table_safe(T,fileName,forceOverwrite)
if isfile(fileName) && ~forceOverwrite
    error('COMPASS:OutputExists', ...
        'Refusing to overwrite existing table: %s',fileName);
end
writetable(T,fileName);
end
