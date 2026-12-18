function Out = evaluate_COMPASS_mooicar_outputs( ...
    COMPASS,Frozen,EvaluationMask,Batch,C)
%EVALUATE_COMPASS_MOOICAR_OUTPUTS Evaluate the reported template metrics.
%   Computes subject-to-prior template fidelity and correspondence between
%   sign-aligned group-average constrained maps and the blind BSNIP2 ERBM
%   and Infomax decompositions. These are the two spatial utility analyses
%   reported in the manuscript.

arguments
    COMPASS (1,1) struct
    Frozen (1,1) struct
    EvaluationMask (1,1) struct
    Batch (1,1) struct
    C (1,1) struct
end

if ~isfolder(C.MOOICAREvaluationDirectory)
    mkdir(C.MOOICAREvaluationDirectory);
end
mask = logical(EvaluationMask.Masks.Primary);
targets = struct();
for t = 1:numel(C.TargetRuns)
    key = char(C.TargetRuns(t));
    targets.(key) = zscore_components(COMPASS.(key).ic_data,mask,key);
end

bankNames = string(Batch.BatchTable.Bank);
BankResults = struct();
summaryParts = cell(numel(bankNames),1);
componentParts = cell(numel(bankNames),1);
blindParts = cell(numel(bankNames),1);

for b = 1:numel(bankNames)
    bank = bankNames(b);
    fprintf('\nEvaluating MOO-ICAR bank: %s\n',bank);
    specification = Batch.BatchTable(Batch.BatchTable.Bank == bank,:);
    [subjectFiles,parameterFile,outputAudit] = locate_subject_outputs( ...
        specification,Batch,C);
    if any(~outputAudit.FileExists)
        writetable(outputAudit,fullfile(C.MOOICAREvaluationDirectory, ...
            bank+"_output_audit.csv"));
        error('COMPASS:IncompleteMOOICAROutput', ...
            '%s is missing %d subject outputs.',bank,sum(~outputAudit.FileExists));
    end

    bankRow = Frozen.BankTable(Frozen.BankTable.Bank == bank,:);
    templateData = single(niftiread(bankRow.File));
    templates = zscore_components(templateData,mask,bank);
    componentCount = size(templates,1);
    if componentCount ~= specification.ExpectedComponents
        error('COMPASS:MOOICARBankCountMismatch', ...
            '%s has %d templates; expected %d.', ...
            bank,componentCount,specification.ExpectedComponents);
    end

    referenceInfo = niftiinfo(bankRow.File);
    result = evaluate_one_bank(bank,subjectFiles,templates,mask, ...
        referenceInfo,targets,Batch.SubjectTable,C);
    groupAverageFile = fullfile(C.MOOICAREvaluationDirectory, ...
        bank+"_group_average_constrained_z.nii");
    save_group_average_nifti(result.GroupAverageMaps,mask, ...
        string(bankRow.File),groupAverageFile);
    result.GroupAverageNifti = string(groupAverageFile);
    result.ParameterFile = parameterFile;
    result.OutputAudit = outputAudit;
    BankResults.(matlab.lang.makeValidName(bank)) = result;
    summaryParts{b} = result.Summary;
    componentParts{b} = result.ComponentMetrics;
    blindParts{b} = result.GroupBlindMatchMetrics;
    writetable(outputAudit,fullfile(C.MOOICAREvaluationDirectory, ...
        bank+"_output_audit.csv"));
end

BankSummary = vertcat(summaryParts{:});
ComponentMetrics = vertcat(componentParts{:});
GroupBlindMatchMetrics = vertcat(blindParts{:});

Out = struct();
Out.SchemaVersion = C.SchemaVersion;
Out.Options = C;
Out.PrimaryEvaluationMask = mask;
Out.BankResults = BankResults;
Out.BankSummary = BankSummary;
Out.ComponentMetrics = ComponentMetrics;
Out.GroupBlindMatchMetrics = GroupBlindMatchMetrics;

save(fullfile(C.MOOICAREvaluationDirectory, ...
    'COMPASS_mooicar_template_utility.mat'),'Out','-v7.3');
writetable(BankSummary,fullfile(C.MOOICAREvaluationDirectory, ...
    'mooicar_bank_summary.csv'));
writetable(ComponentMetrics,fullfile(C.MOOICAREvaluationDirectory, ...
    'mooicar_component_metrics.csv'));
writetable(GroupBlindMatchMetrics,fullfile(C.MOOICAREvaluationDirectory, ...
    'mooicar_group_average_blind_match_metrics.csv'));

fprintf('\nCOMPASS TEMPLATE UTILITY SUMMARY\n');
fprintf('============================================================\n');
disp(BankSummary);
end

function [files,paramFile,audit] = locate_subject_outputs(spec,Batch,C)
bank = string(spec.Bank);
localDirectory = fullfile(C.LocalMOOICARResultRoot, ...
    string(matlab.lang.makeValidName(char(bank))));
paramFile = fullfile(localDirectory,string(spec.Prefix)+"_ica_parameter_info.mat");
if ~isfile(paramFile)
    error('COMPASS:MissingMOOICARParameterFile', ...
        ['Missing %s. Copy the completed cluster directory for %s to ' ...
         '%s before running this section.'],paramFile,bank,localDirectory);
end
loaded = load(paramFile,'sesInfo');
if ~isfield(loaded,'sesInfo')
    error('COMPASS:InvalidMOOICARParameterFile','sesInfo missing.');
end
session = loaded.sesInfo;
if session.numComp ~= spec.ExpectedComponents
    error('COMPASS:MOOICARParameterComponentCount', ...
        '%s reports %d components; expected %d.', ...
        bank,session.numComp,spec.ExpectedComponents);
end
validate_subject_input_order(session,Batch.SubjectTable,bank);

names = strings(0,1);
for k = 1:numel(session.icaOutputFiles)
    if ~isfield(session.icaOutputFiles(k),'ses') || ...
            isempty(session.icaOutputFiles(k).ses)
        continue
    end
    value = string(strtrim(session.icaOutputFiles(k).ses(1).name));
    if isscalar(value) && ~isempty(regexp(value,'_sub\d+_component_ica_','once'))
        names(end+1,1) = value; %#ok<AGROW>
    end
end
if numel(names) ~= height(Batch.SubjectTable)
    error('COMPASS:MOOICARSubjectOutputCount', ...
        '%s parameter file lists %d subject outputs; expected %d.', ...
        bank,numel(names),height(Batch.SubjectTable));
end
files = fullfile(localDirectory,names);
SubjectIndex = Batch.SubjectTable.SubjectIndex;
SubjectID = Batch.SubjectTable.SubjectID;
File = files;
FileExists = isfile(File);
audit = table(repmat(bank,numel(files),1),SubjectIndex,SubjectID,File,FileExists, ...
    'VariableNames',{'Bank','SubjectIndex','SubjectID','File','FileExists'});
end

function validate_subject_input_order(session,expected,bank)
if ~isfield(session,'userInput') || ~isfield(session.userInput,'files')
    error('COMPASS:MOOICARInputAuditUnavailable', ...
        '%s parameter file does not preserve its subject inputs.',bank);
end
files = session.userInput.files;
actual = strings(numel(files),1);
for k = 1:numel(files)
    names = strip(string(cellstr(files(k).name)));
    names = names(strlength(names) > 0);
    if isempty(names)
        error('COMPASS:EmptyMOOICARSubjectInput', ...
            '%s subject %d has no input image.',bank,k);
    end
    base = regexprep(names,',\d+$','');
    if any(base ~= base(1))
        error('COMPASS:MultipleMOOICARSubjectImages', ...
            '%s subject %d uses multiple base images.',bank,k);
    end
    actual(k) = base(1);
end
expectedPaths = string(expected.InputFile);
matchesCluster = paths_match_for_audit(actual,expectedPaths);
matchesLocal = false;
if ismember('LocalInputFile',expected.Properties.VariableNames)
    matchesLocal = paths_match_for_audit(actual,string(expected.LocalInputFile));
end
if ~matchesCluster && ~matchesLocal
    error('COMPASS:MOOICARSubjectOrderMismatch', ...
        ['%s does not use the exact BSNIP2 inputs in the frozen order. ' ...
         'Use BSNIP2_subject_inputs.csv when selecting data in GIFT.'],bank);
end
end

function tf = paths_match_for_audit(actual,expected)
if numel(actual) ~= numel(expected), tf = false; return; end
actual = lower(replace(strip(actual),"\","/"));
expected = lower(replace(strip(expected),"\","/"));
tf = all(actual == expected);
end

function result = evaluate_one_bank( ...
        bank,files,templates,mask,referenceInfo,targets,subjectTable,C)
subjectCount = numel(files);
componentCount = size(templates,1);
voxelCount = size(templates,2);
fidelitySigned = nan(subjectCount,componentCount);
fidelityAbs = nan(subjectCount,componentCount);
sumAligned = zeros(componentCount,voxelCount,'single');

for subject = 1:subjectCount
    maps = read_subject_components( ...
        files(subject),mask,componentCount,referenceInfo,C);
    [signed, absolute, alignedMaps] = ...
        compare_COMPASS_template_maps(maps,templates);
    fidelitySigned(subject,:) = signed;
    fidelityAbs(subject,:) = absolute;
    sumAligned = sumAligned + single(alignedMaps);
end

groupAverage = zscore_rows(double(sumAligned)/subjectCount);
[groupBlindMetrics,groupBlindVectors] = match_group_average_to_blind( ...
    bank,groupAverage,targets,C.TargetRuns);

[subjectGrid,componentGrid] = ndgrid((1:subjectCount)',(1:componentCount)');
ComponentMetrics = table(repmat(bank,subjectCount*componentCount,1), ...
    subjectGrid(:),subjectTable.SubjectID(subjectGrid(:)),componentGrid(:), ...
    fidelitySigned(:),fidelityAbs(:), ...
    'VariableNames',{'Bank','SubjectIndex','SubjectID','BankIndex', ...
    'TemplateFidelitySigned','TemplateFidelityAbs'});

targetMedians = nan(1,numel(C.TargetRuns));
for t = 1:numel(C.TargetRuns)
    values = groupBlindMetrics.MatchedAbsCorr( ...
        groupBlindMetrics.Target == C.TargetRuns(t));
    targetMedians(t) = median(values,'omitnan');
end
Summary = table(bank,subjectCount,componentCount, ...
    median(fidelityAbs,'all','omitnan'),targetMedians(1),targetMedians(2), ...
    'VariableNames',{'Bank','Subjects','Components', ...
    'MedianTemplateFidelityAbs', ...
    'MedianGroupBlindBSNIP2ERBMAbsCorr', ...
    'MedianGroupBlindBSNIP2InfoMaxAbsCorr'});

result = struct();
result.FidelitySigned = fidelitySigned;
result.FidelityAbs = fidelityAbs;
result.GroupAverageMaps = groupAverage;
result.GroupBlindMatchAbsCorr = groupBlindVectors;
result.ComponentMetrics = ComponentMetrics;
result.GroupBlindMatchMetrics = groupBlindMetrics;
result.Summary = Summary;
end

function [metrics,vectors] = match_group_average_to_blind( ...
        bank,groupAverage,targets,targetRuns)
componentCount = size(groupAverage,1);
voxelCount = size(groupAverage,2);
parts = cell(numel(targetRuns),1);
vectors = struct();
for t = 1:numel(targetRuns)
    targetName = targetRuns(t);
    target = targets.(char(targetName));
    signedR = (groupAverage*target')/(voxelCount-1);
    signedR = max(-1,min(1,signedR));
    absoluteR = abs(signedR);
    pairs = matchpairs(1-absoluteR,2);
    linear = sub2ind(size(absoluteR),pairs(:,1),pairs(:,2));
    matchedAbs = nan(1,componentCount);
    matchedSigned = nan(1,componentCount);
    matchedTarget = nan(1,componentCount);
    matchedAbs(pairs(:,1)) = absoluteR(linear);
    matchedSigned(pairs(:,1)) = signedR(linear);
    matchedTarget(pairs(:,1)) = pairs(:,2);
    vectors.(char(targetName)) = matchedAbs;
    parts{t} = table(repmat(bank,componentCount,1), ...
        repmat(targetName,componentCount,1),(1:componentCount)', ...
        matchedTarget',matchedSigned',matchedAbs', ...
        'VariableNames',{'Bank','Target','BankIndex','BlindTargetIC', ...
        'MatchedSignedCorr','MatchedAbsCorr'});
end
metrics = vertcat(parts{:});
end

function maps = read_subject_components(file,mask,componentCount,referenceInfo,C)
info = niftiinfo(file);
if ~isequal(double(info.ImageSize(1:3)),double(referenceInfo.ImageSize(1:3)))
    error('COMPASS:MOOICARSubjectGridSize', ...
        'Subject output grid mismatch: %s',file);
end
affineDifference = max(abs(double(info.Transform.T(:))- ...
    double(referenceInfo.Transform.T(:))));
pixelDifference = max(abs(double(info.PixelDimensions(1:3))- ...
    double(referenceInfo.PixelDimensions(1:3))));
if affineDifference > C.AffineTolerance || ...
        pixelDifference > C.PixelDimensionTolerance
    error('COMPASS:MOOICARSubjectGeometry', ...
        'Subject output geometry mismatch: %s',file);
end
data = niftiread(info);
if ndims(data) ~= 4 || size(data,4) ~= componentCount
    error('COMPASS:MOOICARSubjectComponentCount', ...
        'Expected %d volumes in %s; found size %s.', ...
        componentCount,file,mat2str(size(data)));
end
maps = zscore_components(data,mask,file);
end

function maps = zscore_components(data,mask,label)
componentCount = size(data,4);
maps = zeros(componentCount,nnz(mask));
for component = 1:componentCount
    volume = double(data(:,:,:,component));
    values = volume(mask);
    if any(~isfinite(values))
        error('COMPASS:NonfiniteMOOICARMap', ...
            '%s contains nonfinite values.',label);
    end
    deviation = std(values,0);
    if ~isfinite(deviation) || deviation <= eps
        error('COMPASS:ZeroVarianceMOOICARMap', ...
            '%s component %d has zero variance.',label,component);
    end
    maps(component,:) = (values-mean(values))./deviation;
end
end

function maps = zscore_rows(maps)
means = mean(maps,2);
deviations = std(maps,0,2);
if any(~isfinite(deviations) | deviations <= eps)
    error('COMPASS:InvalidGroupMeanMap', ...
        'A group-average map has zero variance.');
end
maps = (maps-means)./deviations;
end

function save_group_average_nifti(groupAverage,mask,referenceFile,outFile)
componentCount = size(groupAverage,1);
volume = zeros([size(mask),componentCount],'single');
for component = 1:componentCount
    one = zeros(size(mask),'single');
    one(mask) = single(groupAverage(component,:));
    volume(:,:,:,component) = one;
end
write_COMPASS_nifti_strict(volume,string(outFile),string(referenceFile), ...
    ForceOverwrite=true,VerifyRoundTrip=true);
end
