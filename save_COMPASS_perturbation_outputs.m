function Files = save_COMPASS_perturbation_outputs( ...
    baselineResult, componentID, replicate, rawStack, IndexTable, options)
%SAVE_COMPASS_PERTURBATION_OUTPUTS Save viewable spatial trajectories.

runKey = string(baselineResult.ResultsPrefix);
perturbations = unique(string(IndexTable.Perturbation),'stable');
if numel(perturbations) ~= 1
    error('COMPASS:MixedSpatialOutputTable', ...
        'Each spatial output table must contain exactly one perturbation.');
end
perturbation = perturbations(1);
perturbationToken = lower(string(sanitize_token(perturbation)));
componentDirectory = fullfile( ...
    string(options.SaveDirectory), runKey, ...
    sprintf('IC_%03d',componentID), ...
    sprintf('replicate_%02d',replicate), ...
    perturbationToken);
if ~isfolder(componentDirectory)
    mkdir(componentDirectory);
end

stem = sprintf('%s_IC%03d_rep%02d_%s', ...
    runKey,componentID,replicate,perturbationToken);

Files = struct();
Files.RunKey = runKey;
Files.IC = componentID;
Files.Replicate = replicate;
Files.Perturbation = perturbation;
Files.RawTrajectoryNifti = "";
Files.ZScoredTrajectoryNifti = "";
Files.IndexCSV = "";
Files.MetadataMAT = "";
Files.IndividualNiftis = strings(0,1);
Files.FullRunNiftis = strings(0,1);

if options.SaveSpatialTrajectoryNifti
    rawFile = fullfile(componentDirectory,stem + "_raw.nii");
    write_COMPASS_nifti_strict(single(rawStack),rawFile, ...
        string(baselineResult.ic_file), ...
        ForceOverwrite=logical(options.ForceOverwrite), ...
        VerifyRoundTrip=logical(options.VerifyNiftiRoundTrip));
    Files.RawTrajectoryNifti = rawFile;
end

if options.SaveZScoredTrajectoryNifti
    zStack = zscore_stack(rawStack,baselineResult.func_mask);
    zFile = fullfile(componentDirectory,stem + "_zscored.nii");
    write_COMPASS_nifti_strict(single(zStack),zFile, ...
        string(baselineResult.ic_file), ...
        ForceOverwrite=logical(options.ForceOverwrite), ...
        VerifyRoundTrip=logical(options.VerifyNiftiRoundTrip));
    Files.ZScoredTrajectoryNifti = zFile;
end

if options.SaveCSV
    indexFile = fullfile(componentDirectory,stem + "_index.csv");
    write_table_checked(IndexTable,indexFile,options.ForceOverwrite);
    Files.IndexCSV = indexFile;
end

if options.SaveIndividualSpatialNiftis
    Files.IndividualNiftis = strings(size(rawStack,4),1);
    for k = 1:size(rawStack,4)
        dose = IndexTable.SpatialDose(k);
        priority = sanitize_token(IndexTable.PerturbedPriority(k));
        [tierValue,tierLabel] = output_tier(IndexTable,k);
        individualFile = fullfile(componentDirectory,sprintf( ...
            '%s_volume_%02d_dose_%s_%s_%d_priority_%s.nii', ...
            stem,k,numeric_token(dose), ...
            tierLabel,tierValue,priority));
        write_COMPASS_nifti_strict(single(rawStack(:,:,:,k)), ...
            individualFile,string(baselineResult.ic_file), ...
            ForceOverwrite=logical(options.ForceOverwrite), ...
            VerifyRoundTrip=logical(options.VerifyNiftiRoundTrip));
        Files.IndividualNiftis(k) = individualFile;
    end
end

if options.SaveFullRunNiftis
    Files.FullRunNiftis = strings(size(rawStack,4),1);
    for k = 1:size(rawStack,4)
        fullRun = single(baselineResult.ic_data);
        fullRun(:,:,:,componentID) = single(rawStack(:,:,:,k));
        dose = IndexTable.SpatialDose(k);
        fullFile = fullfile(componentDirectory,sprintf( ...
            '%s_volume_%02d_dose_%s_full_run.nii', ...
            stem,k,numeric_token(dose)));
        write_COMPASS_nifti_strict(fullRun,fullFile, ...
            string(baselineResult.ic_file), ...
            ForceOverwrite=logical(options.ForceOverwrite), ...
            VerifyRoundTrip=logical(options.VerifyNiftiRoundTrip));
        Files.FullRunNiftis(k) = fullFile;
    end
end

if options.SaveMAT
    metadataFile = fullfile(componentDirectory,stem + "_metadata.mat");
    if isfile(metadataFile) && ~options.ForceOverwrite
        error('COMPASS:OutputExists', ...
            'Refusing to overwrite existing metadata: %s',metadataFile);
    end
    save(metadataFile,'IndexTable','options','-v7.3');
    Files.MetadataMAT = metadataFile;
end
end

function [tierValue,tierLabel] = output_tier(IndexTable,rowIndex)
if ismember('TargetPillar',IndexTable.Properties.VariableNames) && ...
        string(IndexTable.TargetPillar(rowIndex)) == "Tissue"
    tierValue = IndexTable.PerturbedTissueTier(rowIndex);
    tierLabel = 'tissueTier';
else
    tierValue = IndexTable.PerturbedSpatialTier(rowIndex);
    tierLabel = 'spatialTier';
end
end

function zStack = zscore_stack(rawStack,funcMask)
funcMask = logical(funcMask);
zStack = zeros(size(rawStack),'single');
for k = 1:size(rawStack,4)
    volume = double(rawStack(:,:,:,k));
    vox = volume(funcMask);
    mu = mean(vox,'omitnan');
    sigma = std(vox,0,'omitnan');
    if ~isfinite(sigma) || sigma <= eps
        error('COMPASS:InvalidSpatialExport', ...
            'Volume %d has zero or invalid spatial standard deviation.',k);
    end
    zVolume = zeros(size(volume));
    zVolume(funcMask) = (vox-mu) ./ sigma;
    zStack(:,:,:,k) = single(zVolume);
end
end

function write_table_checked(T,fileName,forceOverwrite)
if isfile(fileName) && ~forceOverwrite
    error('COMPASS:OutputExists', ...
        'Refusing to overwrite existing table: %s',fileName);
end
writetable(T,fileName);
end

function token = numeric_token(value)
token = strrep(sprintf('%.4f',value),'.','p');
end

function token = sanitize_token(value)
value = string(value);
if contains(value,':')
    value = extractBefore(value,':');
end
token = regexprep(char(value),'[^A-Za-z0-9]+','_');
end
