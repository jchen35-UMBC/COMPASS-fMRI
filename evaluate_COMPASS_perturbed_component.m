function Evaluation = evaluate_COMPASS_perturbed_component( ...
    baselineResult, catalogEntry, componentID, perturbedValue, ...
    changedData, options)
%EVALUATE_COMPASS_PERTURBED_COMPONENT Re-evaluate one perturbed component.
%
% Spatial changes recompute Tissue, Spatial, and Anatomical modules before
% rebuilding priority. Tissue-only changes recompute Tissue, while temporal
% changes recompute Temporal. Unchanged component rows are retained from the
% saved baseline run, so priority is reconstructed in the full run context.

arguments
    baselineResult struct
    catalogEntry struct
    componentID (1,1) double {mustBeInteger,mustBePositive}
    perturbedValue
    changedData (1,1) string
    options.VerboseModuleOutput (1,1) logical = false
end

T_tissue = get_saved_table(baselineResult, 'T_tissue', ...
    {'TissueEval','Tables','TissueTier'});
T_spatial = get_saved_table(baselineResult, 'T_spatial', ...
    {'SpatialEval','Tables','SpatialTier'});
T_temporal = get_saved_table(baselineResult, 'T_temporal', ...
    {'TemporalEval','Tables','TemporalTier'});
T_anatomy = get_saved_table(baselineResult, 'T_anatomy', ...
    {'AnatomicalEval','Tables','Anatomy'});

baselineTissue = T_tissue;
baselineSpatial = T_spatial;
baselineTemporal = T_temporal;
baselineAnatomy = T_anatomy;

func_mask = logical(baselineResult.func_mask);
component_nifti_info = baselineResult.ComponentNiftiInfo;
mask_dir = baselineResult.mask_dir;
TR = baselineResult.TR;
manual_mni_affine = [];
if isfield(catalogEntry,'ManualMNIAffine')
    manual_mni_affine = catalogEntry.ManualMNIAffine;
end

if isfield(baselineResult,'COMPASSConfig') && ...
        ~isempty(baselineResult.COMPASSConfig)
    COMPASSConfig = baselineResult.COMPASSConfig;
else
    COMPASSConfig = make_COMPASS_reference_config();
end

capturedOutput = strings(0,1);
switch changedData
    case "tissue"
        expectedSize = size(baselineResult.ic_data(:,:,:,componentID));
        if ~isequal(size(perturbedValue), expectedSize)
            error('COMPASS:PerturbedTissueSizeMismatch', ...
                'Perturbed tissue-test map has the wrong dimensions.');
        end
        oneMap = double(perturbedValue);
        ic_data = cat(4,oneMap,oneMap);

        if options.VerboseModuleOutput
            [~, T_tissue] = evaluate_COMPASS_tissue( ...
                ic_data, func_mask, mask_dir, COMPASSConfig.Tissue);
            capturedOutput(end+1) = "";
        else
            capturedOutput(end+1) = string(evalc( ...
                "[~,T_tissue]=evaluate_COMPASS_tissue(ic_data,func_mask,mask_dir,COMPASSConfig.Tissue);"));
        end
        newTissue = localize_module_row(T_tissue,1,componentID);

        T_tissue = replace_component_row( ...
            baselineTissue,newTissue,componentID);
        T_spatial = baselineSpatial;
        T_temporal = baselineTemporal;
        T_anatomy = baselineAnatomy;

    case "spatial"
        expectedSize = size(baselineResult.ic_data(:,:,:,componentID));
        if ~isequal(size(perturbedValue), expectedSize)
            error('COMPASS:PerturbedSpatialSizeMismatch', ...
                'Perturbed spatial map has the wrong dimensions.');
        end
        % A two-copy batch preserves a four-dimensional array for MATLAB
        % releases that collapse trailing singleton dimensions.
        oneMap = double(perturbedValue);
        ic_data = cat(4,oneMap,oneMap);

        if options.VerboseModuleOutput
            [~, T_tissue] = evaluate_COMPASS_tissue( ...
                ic_data, func_mask, mask_dir, COMPASSConfig.Tissue);
            capturedOutput(end+1) = "";
        else
            capturedOutput(end+1) = string(evalc( ...
                "[~,T_tissue]=evaluate_COMPASS_tissue(ic_data,func_mask,mask_dir,COMPASSConfig.Tissue);"));
        end
        newTissue = localize_module_row(T_tissue,1,componentID);

        if options.VerboseModuleOutput
            [~, T_spatial] = evaluate_COMPASS_spatial( ...
                ic_data, func_mask, COMPASSConfig.Spatial);
            capturedOutput(end+1) = "";
        else
            capturedOutput(end+1) = string(evalc( ...
                "[~,T_spatial]=evaluate_COMPASS_spatial(ic_data,func_mask,COMPASSConfig.Spatial);"));
        end
        newSpatial = localize_module_row(T_spatial,1,componentID);

        if options.VerboseModuleOutput
            [~, T_anatomy] = evaluate_COMPASS_anatomy( ...
                ic_data, func_mask, catalogEntry.AtlasDir, ...
                component_nifti_info, manual_mni_affine, ...
                COMPASSConfig.Anatomy);
            capturedOutput(end+1) = "";
        else
            capturedOutput(end+1) = string(evalc( ...
                "[~,T_anatomy]=evaluate_COMPASS_anatomy(ic_data,func_mask,catalogEntry.AtlasDir,component_nifti_info,manual_mni_affine,COMPASSConfig.Anatomy);"));
        end
        newAnatomy = localize_module_row(T_anatomy,1,componentID);

        T_tissue = replace_component_row( ...
            baselineTissue, newTissue, componentID);
        T_spatial = replace_component_row( ...
            baselineSpatial, newSpatial, componentID);
        T_temporal = baselineTemporal;
        T_anatomy = replace_component_row( ...
            baselineAnatomy, newAnatomy, componentID);

    case "temporal"
        oneCourse = double(perturbedValue(:));
        ic_temporal_data = [oneCourse oneCourse];

        if options.VerboseModuleOutput
            [~, T_temporal] = evaluate_COMPASS_temporal( ...
                ic_temporal_data, 2, TR, COMPASSConfig.Temporal);
            capturedOutput(end+1) = "";
        else
            capturedOutput(end+1) = string(evalc( ...
                "[~,T_temporal]=evaluate_COMPASS_temporal(ic_temporal_data,2,TR,COMPASSConfig.Temporal);"));
        end
        newTemporal = localize_module_row(T_temporal,1,componentID);

        T_tissue = baselineTissue;
        T_spatial = baselineSpatial;
        T_temporal = replace_component_row( ...
            baselineTemporal, newTemporal, componentID);
        T_anatomy = baselineAnatomy;

    otherwise
        error('COMPASS:InvalidChangedData', ...
            'Unknown changed-data category: %s', changedData);
end

if options.VerboseModuleOutput
    [~, ComponentPriorityTable] = ...
        classify_COMPASS_components( ...
        T_tissue, T_spatial, T_temporal, T_anatomy, ...
        COMPASSConfig.Priority);
    capturedOutput(end+1) = "";
else
    capturedOutput(end+1) = string(evalc( ...
        "[~,ComponentPriorityTable]=classify_COMPASS_components(T_tissue,T_spatial,T_temporal,T_anatomy,COMPASSConfig.Priority);"));
end

Evaluation = struct();
Evaluation.ChangedData = changedData;
Evaluation.IC = componentID;
Evaluation.TissueRow = get_component_row(T_tissue, componentID);
Evaluation.SpatialRow = get_component_row(T_spatial, componentID);
Evaluation.TemporalRow = get_component_row(T_temporal, componentID);
Evaluation.AnatomyRow = get_component_row(T_anatomy, componentID);
Evaluation.PriorityRow = get_component_row( ...
    ComponentPriorityTable, componentID);
Evaluation.ModuleOutput = capturedOutput;

end

function T = get_saved_table(S, directField, nestedPath)
if isfield(S,directField) && istable(S.(directField))
    T = S.(directField);
    return
end

value = S;
for k = 1:numel(nestedPath)
    fieldName = nestedPath{k};
    if ~isstruct(value) || ~isfield(value,fieldName)
        error('COMPASS:MissingSavedTable', ...
            'Saved result is missing %s.', directField);
    end
    value = value.(fieldName);
end
if ~istable(value)
    error('COMPASS:InvalidSavedTable', ...
        'Saved result field %s is not a table.', directField);
end
T = value;
end

function T = replace_component_row(T, newRow, componentID)
if ~istable(T) || ~istable(newRow) || ...
        ~ismember('IC',T.Properties.VariableNames) || ...
        ~ismember('IC',newRow.Properties.VariableNames)
    error('COMPASS:InvalidComponentTable', ...
        'Component tables must contain an IC column.');
end

idx = find(double(T.IC) == componentID);
if numel(idx) ~= 1
    error('COMPASS:ComponentRowNotUnique', ...
        'Expected one baseline row for IC %d; found %d.', ...
        componentID, numel(idx));
end
if height(newRow) ~= 1
    error('COMPASS:InvalidPerturbedRow', ...
        'Perturbed module returned %d rows; expected one.', height(newRow));
end

missing = setdiff(T.Properties.VariableNames, ...
    newRow.Properties.VariableNames);
if ~isempty(missing)
    error('COMPASS:PerturbedTableSchemaMismatch', ...
        'Perturbed table is missing variables: %s', ...
        strjoin(missing,', '));
end

newRow.IC(:) = cast(componentID,'like',newRow.IC);
T(idx,:) = newRow(:,T.Properties.VariableNames);
end

function row = get_component_row(T, componentID)
idx = find(double(T.IC) == componentID);
if numel(idx) ~= 1
    error('COMPASS:ComponentRowNotUnique', ...
        'Expected one row for IC %d; found %d.', componentID, numel(idx));
end
row = T(idx,:);
end

function row = localize_module_row(T, rowIndex, componentID)
if ~istable(T) || height(T) < rowIndex || ...
        ~ismember('IC',T.Properties.VariableNames)
    error('COMPASS:InvalidPerturbedModuleOutput', ...
        'Perturbed module did not return the expected component row.');
end
row = T(rowIndex,:);
row.IC(:) = cast(componentID,'like',row.IC);
end
