function Summary = freeze_COMPASS_paper_source_data(options)
%FREEZE_COMPASS_PAPER_SOURCE_DATA Build the portable paper figure snapshot.
%   This maintainer-only step is run after PaperFigureDriver.m. It copies
%   only the exact figure-level data and curated panels needed to redraw the
%   manuscript figures. Subject identifiers, subject-level FNC arrays, raw
%   fMRI data, and machine-specific paths are not included.

arguments
    options.FigureOutputRoot (1,1) string = ""
    options.DestinationRoot (1,1) string = ""
    options.NeuromarkCoverageFile (1,1) string = ""
end

replicationRoot = string(fileparts(mfilename('fullpath')));
suiteRoot = string(fileparts(replicationRoot));
addpath(char(suiteRoot));
environment = setup_COMPASS();
figurePaths = setup_COMPASS_figure_generation( ...
    fullfile(suiteRoot,"figure_generation"));

if strlength(options.FigureOutputRoot) == 0
    options.FigureOutputRoot = figurePaths.OutputRoot;
end
if strlength(options.DestinationRoot) == 0
    options.DestinationRoot = fullfile(replicationRoot,"source_data");
end

workedExampleFile = "COMPASS_worked_example_time_courses.csv";
workedExampleSource = fullfile(options.FigureOutputRoot, ...
    "methods_worked_example","data",workedExampleFile);
assert(isfile(workedExampleSource), ...
    'Run the Methods worked-example figure section before freezing manuscript figures.');
workedExample = readtable(workedExampleSource);
workedExample = workedExample(:,["TimeSeconds","IC42Z","IC87Z"]);

if ~isfolder(options.DestinationRoot)
    mkdir(options.DestinationRoot);
end

specification = table( ...
    ["results_subsection_1";"results_subsection_2"; ...
     "results_subsection_3a";"results_subsection_3b"; ...
     "results_subsection_3c";"results_subsection_3d"; ...
     "results_subsection_4";"results_subsection_5"; ...
     "results_subsection_6"], ...
    ["COMPASS_characterization_figure_data.mat"; ...
     "COMPASS_domain_assignment_figure_data.mat"; ...
     "COMPASS_matched_correlation_figure_data.mat"; ...
     "COMPASS_exact_agreement_figure_data.mat"; ...
     "COMPASS_domain_overlap_figure_data.mat"; ...
     "COMPASS_domain_dice_figure_data.mat"; ...
     "COMPASS_ablation_sensitivity_figure_data.mat"; ...
     "COMPASS_temporal_perturbation_figure_data.mat"; ...
     "COMPASS_template_utility_figure_data.mat"], ...
    'VariableNames',{'Subsection','File'});

for row = 1:height(specification)
    sourceFile = fullfile(options.FigureOutputRoot, ...
        specification.Subsection(row),"data",specification.File(row));
    assert(isfile(sourceFile), ...
        'COMPASS:PaperReplication:MissingFigureData', ...
        ['Figure-level source data were not found: %s. Run the matching ' ...
         'PaperFigureDriver section before freezing the snapshot.'],sourceFile);
    loaded = load(sourceFile,'Data');
    assert(isfield(loaded,'Data'), ...
        'COMPASS:PaperReplication:MissingDataVariable', ...
        'Expected Data in %s.',sourceFile);
    Data = loaded.Data;

    if specification.Subsection(row) == "results_subsection_3a"
        Data = freeze_median_pair_images(Data,sourceFile, ...
            options.DestinationRoot);
    elseif specification.Subsection(row) == "results_subsection_6"
        subsetFile = fullfile(options.FigureOutputRoot,"results_subsection_6", ...
            "fnc_subsets","data",specification.File(row));
        assert(isfile(subsetFile),'Run the split-half section before freezing manuscript figures.');
        subsets = load(subsetFile,'Data');
        subsetConnectivity = subsets.Data.Connectivity;
        assert(isequaln(Data.Connectivity.Order,subsetConnectivity.Order) && ...
            isequaln(Data.Connectivity.GroupMeanFNCR,subsetConnectivity.GroupMeanFNCR), ...
            'Cohort and split-half FNC use different networks or subject data.');
        groups = subsetConnectivity.Groups;
        assert(numel(groups)==2 && sum([groups.Subjects])==Data.Connectivity.Subjects, ...
            'The split-half FNC source must cover both halves of the full cohort.');
        Data = prune_template_utility_data(Data);
        Data.SplitHalfConnectivity = struct('Order',subsetConnectivity.Order, ...
            'Groups',struct('Label',{groups.Label},'Subjects',{groups.Subjects}, ...
            'GroupMeanFNCR',{groups.GroupMeanFNCR},'GroupMeanFNCZ',{groups.GroupMeanFNCZ}));
    end
    Data = sanitize_portable_value(Data);
    SnapshotMetadata = snapshot_metadata(specification.File(row));
    destinationFile = fullfile(options.DestinationRoot, ...
        specification.File(row));
    save_data_if_changed(destinationFile,Data,SnapshotMetadata);
end

freeze_overlay_data(options,environment,options.DestinationRoot);

writetable(workedExample,fullfile(options.DestinationRoot,workedExampleFile));

files = dir(fullfile(options.DestinationRoot,"**","*"));
files = files(~[files.isdir]);
relativeFile = strings(numel(files),1);
bytes = zeros(numel(files),1);
sha256 = strings(numel(files),1);
for fileIndex = 1:numel(files)
    fullName = string(fullfile(files(fileIndex).folder,files(fileIndex).name));
    relativeFile(fileIndex) = relative_path(fullName,options.DestinationRoot);
    bytes(fileIndex) = files(fileIndex).bytes;
    sha256(fileIndex) = COMPASS_sha256_file(fullName);
end
Manifest = table(relativeFile,bytes,sha256, ...
    'VariableNames',{'File','Bytes','SHA256'});
Manifest = sortrows(Manifest,'File');
writetable(Manifest,fullfile(replicationRoot,"source_data_manifest.csv"));

Summary = struct();
Summary.GeneratedAt = datetime('now','TimeZone','local');
Summary.SourceFigureOutputRoot = options.FigureOutputRoot;
Summary.DestinationRoot = options.DestinationRoot;
Summary.Manifest = Manifest;
fprintf('\nPortable COMPASS paper source-data snapshot written to:\n  %s\n', ...
    options.DestinationRoot);
fprintf('Files: %d; total bytes: %d\n',height(Manifest),sum(Manifest.Bytes));
end

function Data = freeze_median_pair_images(Data,sourceFile,destinationRoot)
imageDirectory = fullfile(destinationRoot,"median_pair_maps");
if ~isfolder(imageDirectory), mkdir(imageDirectory); end
sourceDataDirectory = string(fileparts(sourceFile));
sourceFigureDirectory = string(fileparts(sourceDataDirectory));
for variable = ["ImageA","ImageB"]
    for row = 1:height(Data.MedianPairs)
        imageFile = string(Data.MedianPairs.(variable)(row));
        if ~isfile(imageFile)
            [~,name,extension] = fileparts(imageFile);
            imageFile = fullfile(sourceFigureDirectory, ...
                "median_pair_maps",name+extension);
        end
        assert(isfile(imageFile), ...
            'COMPASS:PaperReplication:MissingMedianPairImage', ...
            'Median-pair panel was not found: %s',imageFile);
        [~,name,extension] = fileparts(imageFile);
        destinationFile = fullfile(imageDirectory,name+extension);
        copyfile(imageFile,destinationFile,'f');
        Data.MedianPairs.(variable)(row) = ...
            fullfile("median_pair_maps",name+extension);
    end
end
end

function Data = prune_template_utility_data(Data)
assert(isfield(Data,'Connectivity'), ...
    'COMPASS:PaperReplication:MissingConnectivity', ...
    'Template-utility figure data do not contain Connectivity.');
source = Data.Connectivity;
required = {'Order','GroupMeanFNCR','GroupMeanFNCZ'};
for fieldIndex = 1:numel(required)
    assert(isfield(source,required{fieldIndex}), ...
        'COMPASS:PaperReplication:MissingConnectivityField', ...
        'Connectivity is missing %s.',required{fieldIndex});
end
Data.Connectivity = struct( ...
    'Order',source.Order, ...
    'GroupMeanFNCR',source.GroupMeanFNCR, ...
    'GroupMeanFNCZ',source.GroupMeanFNCZ);
end

function freeze_overlay_data(options,environment,destinationRoot)
if strlength(options.NeuromarkCoverageFile) == 0
    analysisPaths = make_COMPASS_analysis_paths(environment.OutputRoot);
    options.NeuromarkCoverageFile = fullfile( ...
        analysisPaths.NeuromarkCoverage, ...
        "COMPASS_Neuromark_domain_coverage.mat");
end
assert(isfile(options.NeuromarkCoverageFile), ...
    'COMPASS:PaperReplication:MissingCoverageData', ...
    'Merged-domain coverage data were not found: %s', ...
    options.NeuromarkCoverageFile);
loaded = load(options.NeuromarkCoverageFile,'Out');
Out = loaded.Out;

erbm = Out.CoverageByRun.GSP_ERBM;
infomax = Out.CoverageByRun.GSP_InfoMax;
neuromark = Out.NeuromarkCoverage;
OverlayData = struct();
OverlayData.SchemaVersion = "COMPASS-paper-overlay-source-v1";
OverlayData.DomainOrder = string(erbm.DomainOrder(:));
OverlayData.DomainAbbrev = string(erbm.DomainAbbrev(:));
OverlayData.ERBMUnion = logical(erbm.MergedSupport);
OverlayData.InfoMaxUnion = logical(infomax.MergedSupport);
OverlayData.NeuroMarkUnion = logical(neuromark.MergedSupport);
OverlayData.ReferenceNifti = "COMPASS_overlay_reference.nii";

overlayFigureData = fullfile(options.FigureOutputRoot, ...
    "results_subsection_3d","data", ...
    "COMPASS_merged_domain_overlay_figure_data.mat");
if isfile(overlayFigureData)
    source = load(overlayFigureData,'coordinates');
    if isfield(source,'coordinates')
        OverlayData.Coordinates = double(source.coordinates);
    end
end

referenceSource = fullfile(options.FigureOutputRoot, ...
    "results_subsection_3d","maps", ...
    "COMPASS_GSP_ERBM_GSP_Infomax_merged_domain_overlap_left_only.nii");
if ~isfile(referenceSource)
    catalog = make_COMPASS_dataset_catalog(environment);
    index = find(string({catalog.Dataset}) == "GSP" & ...
        string({catalog.Algorithm}) == "ERBM",1);
    assert(~isempty(index),'GSP ERBM is not present in the dataset catalog.');
    referenceSource = string(catalog(index).ic_file);
end
V = icatb_spm_vol(char(referenceSource));
referenceFile = fullfile(destinationRoot,OverlayData.ReferenceNifti);
write_reference_if_changed(referenceFile,V(1));
save_overlay_if_changed(fullfile(destinationRoot, ...
    "COMPASS_merged_domain_overlay_source_data.mat"),OverlayData);
end

function metadata = snapshot_metadata(fileName)
metadata = struct();
metadata.SchemaVersion = "COMPASS-paper-source-data-v1";
metadata.File = string(fileName);
metadata.Scope = ...
    "Exact figure-level values only; no raw fMRI, subject identifiers, " + ...
    "subject-level time courses, or subject-level FNC matrices.";
end

function save_data_if_changed(fileName,Data,SnapshotMetadata)
if isfile(fileName)
    existing = load(fileName,'Data','SnapshotMetadata');
    if isfield(existing,'Data') && isfield(existing,'SnapshotMetadata') && ...
            isequaln(existing.Data,Data) && ...
            isequaln(existing.SnapshotMetadata,SnapshotMetadata)
        return
    end
end
save(fileName,'Data','SnapshotMetadata','-v7');
end

function save_overlay_if_changed(fileName,OverlayData)
if isfile(fileName)
    existing = load(fileName,'OverlayData');
    if isfield(existing,'OverlayData') && ...
            isequaln(existing.OverlayData,OverlayData)
        return
    end
end
save(fileName,'OverlayData','-v7');
end

function write_reference_if_changed(fileName,sourceVolume)
if isfile(fileName)
    try
        existing = icatb_spm_vol(char(fileName));
        sameDimensions = isequal(double(existing(1).dim), ...
            double(sourceVolume.dim));
        sameAffine = max(abs(double(existing(1).mat(:))- ...
            double(sourceVolume.mat(:)))) <= 1e-10;
        if sameDimensions && sameAffine
            return
        end
    catch
        % An unreadable generated reference is replaced below.
    end
end
icatb_write_nifti_data(char(fileName),sourceVolume, ...
    zeros(sourceVolume.dim,'single'), ...
    'COMPASS paper overlay reference geometry');
end

function value = sanitize_portable_value(value)
if isstruct(value)
    for element = 1:numel(value)
        names = fieldnames(value(element));
        for fieldIndex = 1:numel(names)
            name = names{fieldIndex};
            value(element).(name) = ...
                sanitize_portable_value(value(element).(name));
        end
    end
elseif istable(value)
    names = value.Properties.VariableNames;
    for variableIndex = 1:numel(names)
        value.(names{variableIndex}) = ...
            sanitize_portable_value(value.(names{variableIndex}));
    end
elseif iscell(value)
    for cellIndex = 1:numel(value)
        value{cellIndex} = sanitize_portable_value(value{cellIndex});
    end
elseif isstring(value)
    for index = 1:numel(value)
        value(index) = sanitize_text(value(index));
    end
elseif ischar(value) && (isrow(value) || isempty(value))
    value = char(sanitize_text(string(value)));
end
end

function output = sanitize_text(input)
output = input;
isAbsoluteWindows = ~isempty(regexp(char(input),'^[A-Za-z]:[\\/]', 'once'));
isUserPath = contains(input,"\\Users\\",'IgnoreCase',true) || ...
    contains(input,"/Users/",'IgnoreCase',true);
if isAbsoluteWindows || isUserPath
    [~,name,extension] = fileparts(input);
    output = "<source-not-distributed>/"+name+extension;
end
end

function relative = relative_path(fileName,root)
prefix = string(root)+filesep;
relative = erase(string(fileName),prefix);
relative = replace(relative,filesep,"/");
end
