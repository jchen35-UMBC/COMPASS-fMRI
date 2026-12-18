function Batch = write_COMPASS_mooicar_batches(Frozen,C)
%WRITE_COMPASS_MOOICAR_BATCHES Generate auditable GIFT MOO-ICAR batch files.
%
% The saved BSNIP2 GIFT parameter file supplies the original 295 subject
% inputs.  The generated jobs hold subjects, preprocessing, mask, TR, and
% output scaling constant; only the frozen reference bank and output name
% change across jobs.

arguments
    Frozen (1,1) struct
    C (1,1) struct
end
if strlength(strtrim(string(C.Cluster.Root))) == 0
    error('COMPASS:MissingClusterRoot', ...
        ['A remote MOO-ICAR workspace is required to generate cluster ', ...
         'batch files. Set COMPASS_CLUSTER_ROOT or pass ClusterRoot to ', ...
         'make_COMPASS_environment.']);
end
if ~isfile(C.BSNIP2ParameterFile)
    error('COMPASS:MissingBSNIP2ParameterFile', ...
        'Missing BSNIP2 GIFT parameter file: %s',C.BSNIP2ParameterFile);
end
if ~isfile(C.BSNIP2MaskFile)
    error('COMPASS:MissingBSNIP2Mask','Missing BSNIP2 mask: %s',C.BSNIP2MaskFile);
end
if ~isfolder(C.BatchDirectory),mkdir(C.BatchDirectory);end

loaded = load(C.BSNIP2ParameterFile,'sesInfo');
if ~isfield(loaded,'sesInfo')
    error('COMPASS:InvalidBSNIP2ParameterFile','sesInfo is missing.');
end
sesInfo = loaded.sesInfo;
[subjectPaths,subjectTable] = extract_subject_paths(sesInfo);
if height(subjectTable) ~= 295
    warning('COMPASS:UnexpectedBSNIP2SubjectCount', ...
        'Expected 295 subjects but found %d.',height(subjectTable));
end
[localSubjectPaths,localInputListFile] = make_local_subject_inputs( ...
    subjectPaths,C);
subjectTable.LocalInputFile = localSubjectPaths;
writetable(subjectTable,fullfile(C.BatchDirectory,'BSNIP2_subject_inputs.csv'));
writetable(subjectTable,fullfile(C.BatchDirectory, ...
    'BSNIP2_subject_inputs_LOCAL.csv'));
writelines(localSubjectPaths,localInputListFile);

bankNames = C.PrimaryBankNames;
bankNames = unique(bankNames,'stable');

batchRows = cell(numel(bankNames),9);
smokeRows = cell(numel(bankNames),9);
transferRows = cell(2*numel(bankNames)+1,5);
transferCursor = 0;
fullWrapperLines = [ ...
    "% Run after GIFT is on the MATLAB path."; ...
    "% Each call executes a complete independent full MOO-ICAR analysis."];
smokeWrapperLines = [ ...
    "% Run these small jobs before submitting the full analyses."; ...
    "% Inspect output counts, geometry, values, runtime, and convergence."];
for b = 1:numel(bankNames)
    bank = bankNames(b);
    row = find(Frozen.BankTable.Bank==bank,1);
    if isempty(row)
        error('COMPASS:MissingFrozenMOOICARBank','Missing frozen bank %s.',bank);
    end
    localBank = string(Frozen.BankTable.File(row));
    localLabel = string(Frozen.BankTable.LabelFile(row));
    [~,bankBase,bankExt] = fileparts(localBank);
    clusterBank = C.Cluster.BankDirectory+"/"+bankBase+bankExt;
    [~,labelBase,labelExt] = fileparts(localLabel);
    clusterLabel = C.Cluster.BankDirectory+"/"+labelBase+labelExt;
    safeBank = string(matlab.lang.makeValidName(char(bank)));
    prefix = "BSNIP2_MOOICAR_"+safeBank;
    outputDirectory = C.Cluster.OutputDirectory+"/"+safeBank;
    batchFile = fullfile(C.BatchDirectory,"batch_"+prefix+".m");
    write_one_batch(batchFile,subjectPaths,outputDirectory,prefix, ...
        C.Cluster.MaskFile,clusterBank,C);
    batchRows(b,:) = {bank,string(batchFile),localBank,clusterBank, ...
        localLabel,clusterLabel,outputDirectory,prefix, ...
        Frozen.BankTable.NumComponents(row)};
    transferCursor = transferCursor+1;
    transferRows(transferCursor,:) = {bank+"_NIfTI",localBank,clusterBank, ...
        COMPASS_sha256_file(localBank),"Spatial-prior bank"};
    transferCursor = transferCursor+1;
    transferRows(transferCursor,:) = {bank+"_Labels",localLabel,clusterLabel, ...
        COMPASS_sha256_file(localLabel),"GIFT display labels"};
    fullWrapperLines(end+1) = "icatb_batch_file_run('"+ ...
        replace(cluster_batch_path(batchFile,C),"'","''")+"');"; %#ok<AGROW>

    nSmoke=min(C.MOOICAR.SmokeTestSubjects,numel(subjectPaths));
    smokePrefix=prefix+"_SMOKE"+nSmoke;
    smokeOutput=outputDirectory+"_SMOKE"+nSmoke;
    smokeFile=fullfile(C.BatchDirectory,"batch_"+smokePrefix+".m");
    write_one_batch(smokeFile,subjectPaths(1:nSmoke),smokeOutput,smokePrefix, ...
        C.Cluster.MaskFile,clusterBank,C);
    smokeRows(b,:)={bank,string(smokeFile),localBank,clusterBank, ...
        localLabel,clusterLabel,smokeOutput,smokePrefix, ...
        Frozen.BankTable.NumComponents(row)};
    smokeWrapperLines(end+1)="icatb_batch_file_run('"+ ...
        replace(cluster_batch_path(smokeFile,C),"'","''")+"');"; %#ok<AGROW>
end

clusterMask = C.Cluster.MaskFile;
transferCursor = transferCursor+1;
transferRows(transferCursor,:) = {"BSNIP2Mask",C.BSNIP2MaskFile,clusterMask, ...
    COMPASS_sha256_file(C.BSNIP2MaskFile),"Fixed extraction mask"};
BatchTable = cell2table(batchRows,'VariableNames',{'Bank','LocalBatchFile', ...
    'LocalReferenceFile','ClusterReferenceFile','LocalLabelFile', ...
    'ClusterLabelFile','ClusterOutputDirectory','Prefix','ExpectedComponents'});
SmokeBatchTable = cell2table(smokeRows,'VariableNames', ...
    BatchTable.Properties.VariableNames);
TransferManifest = cell2table(transferRows,'VariableNames',{'Item', ...
    'LocalFile','ClusterFile','SHA256','Purpose'});
writetable(BatchTable,fullfile(C.BatchDirectory,'mooicar_batch_manifest.csv'));
GUISetupTable = BatchTable(:,{'Bank','ClusterReferenceFile', ...
    'ClusterLabelFile','ClusterOutputDirectory','Prefix','ExpectedComponents'});
writetable(GUISetupTable,fullfile(C.BatchDirectory,'GIFT_GUI_SETUP.csv'));
LocalMaskFile = repmat(string(C.BSNIP2MaskFile),height(BatchTable),1);
LocalOutputDirectory = strings(height(BatchTable),1);
for b = 1:height(BatchTable)
    LocalOutputDirectory(b) = fullfile(C.LocalMOOICARResultRoot, ...
        string(matlab.lang.makeValidName(char(BatchTable.Bank(b)))));
    if ~isfolder(LocalOutputDirectory(b)),mkdir(LocalOutputDirectory(b));end
end
GUISetupLocal = table(BatchTable.Bank,BatchTable.LocalReferenceFile, ...
    BatchTable.LocalLabelFile,LocalMaskFile,LocalOutputDirectory, ...
    BatchTable.Prefix,BatchTable.ExpectedComponents, ...
    'VariableNames',{'Bank','ReferenceFile','LabelFile','MaskFile', ...
    'OutputDirectory','Prefix','ExpectedComponents'});
writetable(GUISetupLocal,fullfile(C.BatchDirectory,'GIFT_GUI_SETUP_LOCAL.csv'));
writetable(SmokeBatchTable,fullfile(C.BatchDirectory, ...
    'mooicar_smoke_batch_manifest.csv'));
writetable(TransferManifest,fullfile(C.BatchDirectory,'transfer_manifest.csv'));

wrapperFile = fullfile(C.BatchDirectory,'run_all_COMPASS_template_mooicar.m');
writelines(fullWrapperLines,wrapperFile);
smokeWrapperFile = fullfile(C.BatchDirectory, ...
    'run_smoke_COMPASS_template_mooicar.m');
writelines(smokeWrapperLines,smokeWrapperFile);
readmeFile = fullfile(C.BatchDirectory,'README_MOOICAR.txt');
writelines(make_readme(C,wrapperFile),readmeFile);

Batch = struct();
Batch.SchemaVersion = C.SchemaVersion;
Batch.SubjectTable = subjectTable;
Batch.BatchTable = BatchTable;
Batch.GUISetupTable = GUISetupTable;
Batch.GUISetupLocal = GUISetupLocal;
Batch.SmokeBatchTable = SmokeBatchTable;
Batch.TransferManifest = TransferManifest;
Batch.WrapperFile = string(wrapperFile);
Batch.SmokeWrapperFile = string(smokeWrapperFile);
Batch.ReadmeFile = string(readmeFile);
Batch.LocalInputListFile = string(localInputListFile);
save(fullfile(C.BatchDirectory,'COMPASS_mooicar_batch_specification.mat'), ...
    'Batch','-v7.3');

fprintf('\nGenerated %d GIFT MOO-ICAR batch files.\n',height(BatchTable));
fprintf('Transfer manifest: %s\n',fullfile(C.BatchDirectory,'transfer_manifest.csv'));
fprintf('Cluster root: %s\n',C.Cluster.Root);
fprintf('Paste-ready local GUI input list: %s\n',localInputListFile);
end

function [localPaths,listFile] = make_local_subject_inputs(clusterPaths,C)
if ~isfield(C,'LocalBSNIP2DataRoot') || ~isfolder(C.LocalBSNIP2DataRoot)
    error('COMPASS:MissingLocalBSNIP2DataRoot', ...
        'Missing local BSNIP2 data root: %s',string(C.LocalBSNIP2DataRoot));
end
marker = "/BSNIP2_295HC/";
localPaths = strings(size(clusterPaths));
for s = 1:numel(clusterPaths)
    normalized = replace(clusterPaths(s),"\\","/");
    markerPosition = strfind(char(normalized),char(marker));
    if isempty(markerPosition)
        error('COMPASS:UnexpectedBSNIP2ClusterPath', ...
            'Cannot map frozen BSNIP2 path to the local mirror: %s', ...
            clusterPaths(s));
    end
    relativePath = extractAfter(normalized, ...
        markerPosition(end)+strlength(marker)-1);
    parts = split(relativePath,"/");
    localPaths(s) = string(fullfile(C.LocalBSNIP2DataRoot,parts{:}));
end
missing = ~isfile(localPaths);
if any(missing)
    examples = strjoin(localPaths(find(missing,3,'first')),newline);
    error('COMPASS:MissingLocalBSNIP2Inputs', ...
        '%d mapped local BSNIP2 files are missing. Examples:\n%s', ...
        nnz(missing),examples);
end
if numel(unique(lower(localPaths))) ~= numel(localPaths)
    error('COMPASS:DuplicateLocalBSNIP2Inputs', ...
        'Mapped local BSNIP2 paths are not unique.');
end
listFile = fullfile(C.BatchDirectory,'BSNIP2_GIFT_GUI_INPUTS_LOCAL.txt');
end

function [paths,T] = extract_subject_paths(sesInfo)
if ~isfield(sesInfo,'userInput') || ~isfield(sesInfo.userInput,'files')
    error('COMPASS:MissingBSNIP2InputFiles', ...
        'sesInfo.userInput.files is unavailable.');
end
files = sesInfo.userInput.files;
n = numel(files);
paths = strings(n,1);
timepoints = nan(n,1);
for s = 1:n
    names = string(cellstr(files(s).name));
    names = strip(names(strlength(strip(names))>0));
    if isempty(names)
        error('COMPASS:EmptyBSNIP2SubjectInput','Subject %d has no files.',s);
    end
    first = regexprep(names(1),',\d+$','');
    base = regexprep(names,',\d+$','');
    if any(base~=first)
        error('COMPASS:MultipleBSNIP2FilesPerSession', ...
            'Subject %d contains more than one base image.',s);
    end
    paths(s)=first;
    timepoints(s)=numel(names);
end
if numel(unique(paths))~=n
    error('COMPASS:DuplicateBSNIP2SubjectInputs', ...
        'BSNIP2 subject input paths are not unique.');
end
SubjectIndex=(1:n)';
SubjectID="sub"+compose('%03d',SubjectIndex);
Site=strings(n,1);
for s=1:n
    [~,baseName]=fileparts(paths(s));
    token=split(baseName,"_");
    Site(s)=token(1);
end
T=table(SubjectIndex,SubjectID,Site,paths,timepoints, ...
    'VariableNames',{'SubjectIndex','SubjectID','Site','InputFile','Timepoints'});
end

function write_one_batch(file,inputs,outputDir,prefix,maskFile,refFile,C)
lines = strings(0,1);
lines(end+1) = "% Auto-generated by write_COMPASS_mooicar_batches.";
lines(end+1) = "% Do not change inputs or preprocessing differently between banks.";
lines(end+1) = "modalityType = 'fMRI';";
lines(end+1) = sprintf('TR = %.12g;',C.MOOICAR.TR);
lines(end+1) = "parallel_info.mode = '"+C.MOOICAR.ParallelMode+"';";
lines(end+1) = sprintf('parallel_info.num_workers = %d;',C.MOOICAR.NumWorkers);
lines(end+1) = "perfType = 1;";
lines(end+1) = "dataSelectionMethod = 4;";
lines(end+1) = "input_data_file_patterns = {";
for k = 1:numel(inputs)
    suffix = ";";
    lines(end+1) = "    '"+replace(inputs(k),"'","''")+"'"+suffix; %#ok<AGROW>
end
lines(end+1) = "};";
lines(end+1) = "input_design_matrices = {};";
lines(end+1) = sprintf('dummy_scans = %d;',C.MOOICAR.DummyScans);
lines(end+1) = "outputDir = '"+replace(outputDir,"'","''")+"';";
lines(end+1) = "if ~isfolder(outputDir), mkdir(outputDir); end";
lines(end+1) = "prefix = '"+replace(prefix,"'","''")+"';";
lines(end+1) = "maskFile = '"+replace(maskFile,"'","''")+"';";
lines(end+1) = sprintf('preproc_type = %d;',C.MOOICAR.PreprocType);
lines(end+1) = sprintf('scaleType = %d;',C.MOOICAR.ScaleType);
lines(end+1) = "algoType = 'moo-icar';";
lines(end+1) = "refFiles = '"+replace(refFile,"'","''")+"';";
lines(end+1) = "display_results = 0;";
writelines(lines,file);
end

function path = cluster_batch_path(localFile,C)
[~,name,ext] = fileparts(localFile);
path = C.Cluster.Root+"/MOOICARBatches/"+name+ext;
end

function lines = make_readme(C,wrapperFile)
[~,wrapperName,wrapperExt] = fileparts(wrapperFile);
clusterWrapper = C.Cluster.Root+"/MOOICARBatches/"+wrapperName+wrapperExt;
clusterSmokeWrapper = C.Cluster.Root+ ...
    "/MOOICARBatches/run_smoke_COMPASS_template_mooicar.m";
lines = [ ...
    "COMPASS template-utility MOO-ICAR jobs"; ...
    ""; ...
    "1. Copy every file in transfer_manifest.csv to its ClusterFile path."; ...
    "2. Copy this entire MOOICARBatches directory to:"; ...
    "   "+C.Cluster.Root+"/MOOICARBatches"; ...
    "3. Verify SHA-256 hashes after transfer."; ...
    "4. Start MATLAB on the cluster and add GIFT to the MATLAB path."; ...
    "5. First run the 10-subject smoke jobs:"; ...
    "   run('"+clusterSmokeWrapper+"')"; ...
    "6. Inspect smoke output counts, geometry, finite values, and runtime."; ...
    "7. Then run full jobs separately when possible, or use:"; ...
    "   icatb_batch_file_run('<one generated full batch file>')"; ...
    "8. The optional sequential full wrapper is:"; ...
    "   run('"+clusterWrapper+"')"; ...
    ""; ...
    "Do not point these jobs at an existing blind-ICA output directory."; ...
    "The selected, not-retained, and NeuroMark jobs differ only in refFiles,"; ...
    "prefix, and outputDir. All target data and processing settings are fixed."; ...
    "The paired .txt files are GUI/report labels only and do not enter MOO-ICAR."; ...
    "For GUI use, select each row's ClusterReferenceFile as the template,"; ...
    "ClusterLabelFile as its label file, and ClusterOutputDirectory as output."];
end
