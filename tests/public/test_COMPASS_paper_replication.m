function tests = test_COMPASS_paper_replication
% Portable checks for the frozen manuscript figure-input package.
tests = functiontests(localfunctions);
end

function testFrozenSourceDataIntegrity(testCase)
report = validate_COMPASS_paper_source_data();
verifyTrue(testCase,all(report.Exists));
verifyTrue(testCase,all(report.BytesMatch));
verifyTrue(testCase,all(report.HashMatch));
end

function testTemplateSnapshotExcludesSubjectLevelFNC(testCase)
root = paper_source_root();
loaded = load(fullfile(root, ...
    "COMPASS_template_utility_figure_data.mat"),'Data');
connectivity = loaded.Data.Connectivity;
verifyEqual(testCase,sort(string(fieldnames(connectivity))), ...
    sort(["Order";"GroupMeanFNCR";"GroupMeanFNCZ"]));
verifyEqual(testCase,size(connectivity.GroupMeanFNCR),[54 54]);
verifyEqual(testCase,height(connectivity.Order),54);
split = loaded.Data.SplitHalfConnectivity;
verifyEqual(testCase,split.Order,connectivity.Order);
verifyEqual(testCase,[split.Groups.Subjects],[148 147]);
verifyEqual(testCase,sort(string(fieldnames(split.Groups))), ...
    sort(["Label";"Subjects";"GroupMeanFNCR";"GroupMeanFNCZ"]));
for group = split.Groups
    verifyEqual(testCase,size(group.GroupMeanFNCR),[54 54]);
end
end

function testMergedOverlaySnapshotContainsOnlyGroupUnions(testCase)
root = paper_source_root();
loaded = load(fullfile(root, ...
    "COMPASS_merged_domain_overlay_source_data.mat"),'OverlayData');
data = loaded.OverlayData;
verifyClass(testCase,data.ERBMUnion,'logical');
verifyClass(testCase,data.InfoMaxUnion,'logical');
verifyClass(testCase,data.NeuroMarkUnion,'logical');
verifyEqual(testCase,size(data.ERBMUnion,4),7);
verifyEqual(testCase,size(data.InfoMaxUnion),size(data.ERBMUnion));
verifyEqual(testCase,size(data.NeuroMarkUnion),size(data.ERBMUnion));
verifyTrue(testCase,isfile(fullfile(root,data.ReferenceNifti)));
end

function testSnapshotsContainNoPrivateAbsolutePathsOrSubjectArrays(testCase)
root = paper_source_root();
files = dir(fullfile(root,"*.mat"));
for fileIndex = 1:numel(files)
    loaded = load(fullfile(files(fileIndex).folder,files(fileIndex).name));
    [texts,names] = collect_text_and_field_names(loaded);
    hasWindowsUserPath = contains(texts,"\\Users\\",'IgnoreCase',true);
    hasUnixUserPath = contains(texts,"/Users/",'IgnoreCase',true);
    verifyFalse(testCase,any(hasWindowsUserPath | hasUnixUserPath), ...
        sprintf('Private path found in %s.',files(fileIndex).name));
    forbidden = ["SubjectIDs","SubjectFNCROriginalOrder", ...
        "SubjectFNCZOriginalOrder","SubjectTimepoints","SubjectGroups"];
    verifyEmpty(testCase,intersect(names,forbidden), ...
        sprintf('Subject-level field found in %s.',files(fileIndex).name));
end
end

function testReleaseBuilderUsesAllowlist(testCase)
temporaryRoot = string(tempname);
cleanup = onCleanup(@()remove_if_present(temporaryRoot));
destination = fullfile(temporaryRoot,"COMPASS-fMRI");
summary = build_COMPASS_release_package( ...
    DestinationRoot=destination,Overwrite=false,CreateZip=false);
verifyTrue(testCase,isfile(fullfile(destination,"README.md")));
verifyTrue(testCase,isfile(fullfile(destination,"LICENSE")));
verifyTrue(testCase,isfile(fullfile(destination,"THIRD_PARTY_NOTICES.md")));
verifyTrue(testCase,isfile(fullfile(destination,"AnatomicalAtlases", ...
    "README.md")));
verifyTrue(testCase,isfile(fullfile(destination, ...
    "paper_replication","source_data_manifest.csv")));
verifyTrue(testCase,isfile(fullfile(destination,"mask_preparation", ...
    "build_COMPASS_group_mean_epi.m")));
verifyTrue(testCase,isfile(fullfile(destination,"mask_preparation", ...
    "prepare_COMPASS_tissue_masks.sh")));
verifyTrue(testCase,isfile(fullfile(destination,"mask_preparation", ...
    "PROVENANCE.md")));
verifyTrue(testCase,isfile(fullfile(destination,"RELEASE_MANIFEST.csv")));
verifyFalse(testCase,isfolder(fullfile(destination,"archive")));
verifyFalse(testCase,isfolder(fullfile(destination,"legacy")));
verifyFalse(testCase,isfolder(fullfile(destination, ...
    "figure_generation","output")));
verifyFalse(testCase,isfolder(fullfile(destination, ...
    "paper_replication","output")));
verifyFalse(testCase,isfolder(fullfile(destination,"tests","local")));
verifyFalse(testCase,isfile(fullfile(destination,"AnatomicalAtlases", ...
    "Yeo2011_7Networks_3mm.nii.gz")));
verifyTrue(testCase,isfile(fullfile(destination,"prepare_COMPASS_yeo_atlas.m")));
verifyTrue(testCase,summary.LicensePresent);
end

function root = paper_source_root()
testDirectory = string(fileparts(mfilename('fullpath')));
suiteRoot = string(fileparts(fileparts(testDirectory)));
root = fullfile(suiteRoot,"paper_replication","source_data");
end

function [texts,names] = collect_text_and_field_names(value)
texts = strings(0,1);
names = strings(0,1);
if isstruct(value)
    fields = string(fieldnames(value));
    names = [names;fields];
    for element = 1:numel(value)
        for fieldIndex = 1:numel(fields)
            [childText,childNames] = collect_text_and_field_names( ...
                value(element).(fields(fieldIndex)));
            texts = [texts;childText]; %#ok<AGROW>
            names = [names;childNames]; %#ok<AGROW>
        end
    end
elseif istable(value)
    variables = string(value.Properties.VariableNames);
    names = [names;variables(:)];
    for variableIndex = 1:numel(variables)
        [childText,childNames] = collect_text_and_field_names( ...
            value.(variables(variableIndex)));
        texts = [texts;childText]; %#ok<AGROW>
        names = [names;childNames]; %#ok<AGROW>
    end
elseif iscell(value)
    for cellIndex = 1:numel(value)
        [childText,childNames] = collect_text_and_field_names(value{cellIndex});
        texts = [texts;childText]; %#ok<AGROW>
        names = [names;childNames]; %#ok<AGROW>
    end
elseif isstring(value) || ischar(value) || iscategorical(value)
    texts = string(value(:));
end
end

function remove_if_present(pathName)
if isfolder(pathName)
    rmdir(pathName,'s');
end
end
