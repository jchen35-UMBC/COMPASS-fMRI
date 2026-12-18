function Data = collect_COMPASS_selected_connectivity_heatmap_data(options)
%COLLECT_COMPASS_SELECTED_CONNECTIVITY_HEATMAP_DATA Calculate reported FNC.
%   Static FNC is calculated separately for each BSNIP2 participant from
%   the 54 MOO-ICAR time courses, averaged in Fisher-z space, and returned
%   on the correlation scale in the manuscript's functional-domain order.
%   SplitHalf adds site-balanced half-sample means. SubjectGroups can instead
%   supply a custom SubjectIndex/Group table keyed by GIFT subject number.

arguments
    options.TemplateUtilityRoot (1,1) string = ""
    options.SubjectTimecourseDirectory (1,1) string = ""
    options.SubjectTimecoursePattern (1,1) string = ...
        "BSNIP2_MOOICAR_COMPASS_Selected_sub*_timecourses_ica_s1_.nii"
    options.ExpectedSubjects (1,1) double {mustBeInteger,mustBePositive} = 295
    options.LinearDetrend (1,1) logical = true
    options.SplitHalf (1,1) logical = false
    options.SplitSeed (1,1) double {mustBeInteger,mustBeNonnegative} = 1731
    options.SubjectGroups table = table()
end

if strlength(options.TemplateUtilityRoot) == 0
    paths = make_COMPASS_analysis_paths();
    options.TemplateUtilityRoot = paths.TemplateUtility;
end
auditFile = fullfile(options.TemplateUtilityRoot, ...
    "template_bank_component_audit.csv");
assert(isfile(auditFile), ...
    'COMPASS:PaperFigures:MissingSelectedConnectivityInput', ...
    'Required component-order audit was not found: %s',auditFile);
if strlength(options.SubjectTimecourseDirectory) == 0
    options.SubjectTimecourseDirectory = fullfile( ...
        options.TemplateUtilityRoot,"MOOICARResults","COMPASS_Selected");
end

Order = build_component_order(auditFile);
componentCount = height(Order);
assert(componentCount == 54 && isequal(sort(Order.BankIndex),(1:54)'), ...
    'COMPASS:PaperFigures:SelectedConnectivityOrder', ...
    'Expected exactly one audited row for each selected bank index 1--54.');

[subjectFiles,subjectIDs] = find_subject_timecourses( ...
    options.SubjectTimecourseDirectory,options.SubjectTimecoursePattern, ...
    options.ExpectedSubjects);
subjectGroups = options.SubjectGroups;
if options.SplitHalf
    assert(isempty(subjectGroups), ...
        'COMPASS:PaperFigures:ConflictingFNCGroups', ...
        'Specify either SplitHalf or SubjectGroups.');
    subjectGroups = split_subjects_by_site(subjectIDs, ...
        options.TemplateUtilityRoot,options.SplitSeed);
end
if ~isempty(subjectGroups)
    [subjectGroups,groupRows] = validate_subject_groups(subjectGroups,subjectIDs);
end

[subjectR,subjectZ,timepoints] = calculate_subject_fnc( ...
    subjectFiles,subjectIDs,componentCount,options.LinearDetrend);
[groupMeanR,groupMeanZ] = mean_fnc(subjectZ);
orderIndex = double(Order.OriginalRow);

Data = struct();
Data.TemplateUtilityRoot = options.TemplateUtilityRoot;
Data.AuditFile = auditFile;
Data.SubjectTimecourseDirectory = options.SubjectTimecourseDirectory;
Data.SubjectTimecoursePattern = options.SubjectTimecoursePattern;
Data.Order = Order;
Data.OrderIndex = orderIndex;
Data.Subjects = numel(subjectIDs);
Data.SubjectIDs = subjectIDs;
Data.SubjectTimepoints = timepoints;
Data.SubjectFNCROriginalOrder = subjectR;
Data.SubjectFNCZOriginalOrder = subjectZ;
Data.GroupMeanFNCROriginalOrder = groupMeanR;
Data.GroupMeanFNCZOriginalOrder = groupMeanZ;
Data.GroupMeanFNCR = groupMeanR(orderIndex,orderIndex);
Data.GroupMeanFNCZ = groupMeanZ(orderIndex,orderIndex);
Data.LinearDetrend = options.LinearDetrend;
if ~isempty(subjectGroups)
    labels = unique(subjectGroups.Group,'stable');
    Data.SubjectGroups = subjectGroups;
    for groupIndex = 1:numel(labels)
        label = labels(groupIndex);
        rows = groupRows(subjectGroups.Group == label);
        [meanR,meanZ] = mean_fnc(subjectZ(:,:,rows));
        Data.Groups(groupIndex) = struct('Label',label,'Subjects',numel(rows), ...
            'GroupMeanFNCR',meanR(orderIndex,orderIndex), ...
            'GroupMeanFNCZ',meanZ(orderIndex,orderIndex));
    end
end
end

function split = split_subjects_by_site(subjectIDs,root,seed)
assert(numel(subjectIDs) >= 2,'COMPASS:PaperFigures:TooFewFNCSubjects', ...
    'A split-half comparison requires at least two subjects.');
batchFile = fullfile(root,"MOOICARBatches", ...
    "COMPASS_mooicar_batch_specification.mat");
assert(isfile(batchFile),'COMPASS:PaperFigures:MissingFNCBatch', ...
    'Site-balanced FNC splitting requires the batch specification: %s',batchFile);
saved = load(batchFile,'Batch');
subjects = sortrows(saved.Batch.SubjectTable,'SubjectIndex');
assert(isequal(subjects.SubjectIndex,subjectIDs), ...
    'COMPASS:PaperFigures:FNCBatchSubjectOrder', ...
    'Batch subject indices must match the GIFT time-course subject numbers.');
sites = strip(string(subjects.Site));
assert(all(~ismissing(sites) & strlength(sites) > 0), ...
    'COMPASS:PaperFigures:MissingFNCSites', ...
    'Each subject must have a site in the batch specification.');

stream = RandStream('mt19937ar','Seed',seed);
labels = repmat("Half B",numel(subjectIDs),1);
halfACount = 0;
assignedCount = 0;
for site = unique(sites)'
    rows = find(sites == site);
    rows = rows(randperm(stream,numel(rows)));
    takeA = floor(numel(rows)/2);
    % Give the extra participant from an odd-sized site to the smaller half.
    if mod(numel(rows),2) == 1 && 2*halfACount <= assignedCount
        takeA = takeA + 1;
    end
    labels(rows(1:takeA)) = "Half A";
    halfACount = halfACount + takeA;
    assignedCount = assignedCount + numel(rows);
end
split = table(subjectIDs,labels,sites, ...
    'VariableNames',{'SubjectIndex','Group','Site'});
split = sortrows(split,{'Group','SubjectIndex'});
end

function [groups,rows] = validate_subject_groups(groups,subjectIDs)
assert(all(ismember(["SubjectIndex","Group"],groups.Properties.VariableNames)), ...
    'COMPASS:PaperFigures:FNCGroupSchema', ...
    'SubjectGroups requires SubjectIndex and Group columns.');
indices = groups.SubjectIndex;
labels = strip(string(groups.Group));
assert(isnumeric(indices) && iscolumn(indices) && iscolumn(labels) && ...
    all(~ismissing(labels) & strlength(labels) > 0), ...
    'COMPASS:PaperFigures:FNCGroupSchema', ...
    'Provide a numeric GIFT subject index and a nonempty group label per row.');
[found,rows] = ismember(indices,subjectIDs);
assert(all(found) && numel(unique(indices)) == height(groups), ...
    'COMPASS:PaperFigures:FNCGroupSubjectIDs', ...
    'Each GIFT subject index in SubjectGroups must be valid and appear once.');
groups.Group = labels;
end

function [meanR,meanZ] = mean_fnc(subjectZ)
meanZ = mean(subjectZ,3,'omitnan');
meanR = tanh(meanZ);
end

function Order = build_component_order(auditFile)
audit = readtable(auditFile,"TextType","string", ...
    'VariableNamingRule','preserve');
required = ["Bank","BankIndex","SourceIC","SignFlipped", ...
    "PriorityClass","ExpandedDomains"];
missing = setdiff(required,string(audit.Properties.VariableNames));
assert(isempty(missing), ...
    'COMPASS:PaperFigures:SelectedConnectivityAuditSchema', ...
    'Missing audit variables: %s',strjoin(missing,', '));

audit = audit(string(audit.Bank) == "COMPASS_Selected",:);
audit = sortrows(audit,"BankIndex");
expanded = string(audit.ExpandedDomains);
primary = strings(height(audit),1);
for row = 1:height(audit)
    tokens = split(expanded(row),';');
    tokens = strip(tokens(strlength(strip(tokens)) > 0));
    assert(~isempty(tokens), ...
        'COMPASS:PaperFigures:SelectedConnectivityMissingDomain', ...
        'Selected bank index %d has no expanded-domain assignment.', ...
        audit.BankIndex(row));
    primary(row) = tokens(1);
end

domainNames = ["Subcortical";"Auditory";"Sensorimotor";"Visual"; ...
    "Cognitive Control";"Default Mode";"Cerebellar"];
domainShort = ["SC";"AU";"SM";"VI";"CC";"DM";"CB"];
domainOrder = nan(height(audit),1);
for domainIndex = 1:numel(domainNames)
    domainOrder(primary == domainNames(domainIndex)) = domainIndex;
end
assert(all(isfinite(domainOrder)), ...
    'COMPASS:PaperFigures:SelectedConnectivityUnknownDomain', ...
    'At least one selected component has an unrecognized primary domain.');

signFlipped = parse_logical_column(audit.SignFlipped);
Order = table(double(audit.BankIndex),double(audit.SourceIC), ...
    signFlipped,string(audit.PriorityClass),expanded,primary,domainOrder, ...
    (1:height(audit))', ...
    'VariableNames',{'BankIndex','SourceIC','SignFlipped', ...
    'PriorityClass','ExpandedDomains','PrimaryDomain','DomainOrder', ...
    'OriginalRow'});
Order = sortrows(Order,{'DomainOrder','BankIndex'});
Order.DisplayIndex = (1:height(Order))';
Order.DomainShort = strings(height(Order),1);
for domainIndex = 1:numel(domainNames)
    Order.DomainShort(Order.PrimaryDomain == domainNames(domainIndex)) = ...
        domainShort(domainIndex);
end
Order = movevars(Order,{'DisplayIndex','DomainShort'}, ...
    'After','PrimaryDomain');
end

function values = parse_logical_column(column)
if islogical(column)
    values = column(:);
elseif isnumeric(column)
    values = logical(column(:));
else
    text = lower(strip(string(column(:))));
    assert(all(ismember(text,["0","1","false","true","no","yes"])), ...
        'COMPASS:PaperFigures:SelectedConnectivitySignFlip', ...
        'SignFlipped contains an unrecognized value.');
    values = ismember(text,["1","true","yes"]);
end
end

function [files,subjectIDs] = find_subject_timecourses( ...
        directory,pattern,expectedSubjects)
assert(isfolder(directory), ...
    'COMPASS:PaperFigures:MissingSubjectTimecourseDirectory', ...
    'Subject time-course directory was not found: %s',directory);
listing = dir(fullfile(directory,pattern));
listing = listing(~[listing.isdir]);
assert(numel(listing) == expectedSubjects, ...
    'COMPASS:PaperFigures:SubjectTimecourseCount', ...
    'Expected %d subject time-course files but found %d in %s.', ...
    expectedSubjects,numel(listing),directory);

subjectIDs = nan(numel(listing),1);
for index = 1:numel(listing)
    token = regexp(listing(index).name,'_sub(\d+)_timecourses_', ...
        'tokens','once');
    assert(~isempty(token), ...
        'COMPASS:PaperFigures:SubjectTimecourseName', ...
        'Could not identify a subject number in %s.',listing(index).name);
    subjectIDs(index) = str2double(token{1});
end
[subjectIDs,order] = sort(subjectIDs);
listing = listing(order);
assert(numel(unique(subjectIDs)) == expectedSubjects && ...
    isequal(subjectIDs(:),(1:expectedSubjects)'), ...
    'COMPASS:PaperFigures:SubjectTimecourseIDs', ...
    'Expected one subject time-course file for every ID 1--%d.', ...
    expectedSubjects);
files = strings(expectedSubjects,1);
for index = 1:expectedSubjects
    files(index) = fullfile(string(listing(index).folder), ...
        string(listing(index).name));
end
end

function [subjectR,subjectZ,timepoints] = calculate_subject_fnc( ...
        files,subjectIDs,componentCount,linearDetrend)
subjectCount = numel(files);
subjectR = nan(componentCount,componentCount,subjectCount);
subjectZ = nan(componentCount,componentCount,subjectCount);
timepoints = nan(subjectCount,1);
for subjectIndex = 1:subjectCount
    timecourses = load_subject_timecourses(files(subjectIndex),componentCount);
    timepoints(subjectIndex) = size(timecourses,1);
    if linearDetrend, timecourses = detrend(timecourses,'linear'); end
    courseSD = std(timecourses,0,1);
    assert(all(isfinite(courseSD) & courseSD > 0), ...
        'COMPASS:PaperFigures:SubjectFNCConstantCourse', ...
        'Subject %d has a constant or nonfinite constrained time course.', ...
        subjectIDs(subjectIndex));
    correlation = corr(timecourses,'Rows','pairwise');
    assert(all(isfinite(correlation),'all') && ...
        max(abs(correlation),[],'all') <= 1+1e-12, ...
        'COMPASS:PaperFigures:SubjectFNCRange', ...
        'Invalid correlations were calculated for subject %d.', ...
        subjectIDs(subjectIndex));
    clipped = max(-1+1e-7,min(1-1e-7,correlation));
    fisherZ = atanh(clipped);
    correlation(1:componentCount+1:end) = 0;
    fisherZ(1:componentCount+1:end) = 0;
    subjectR(:,:,subjectIndex) = correlation;
    subjectZ(:,:,subjectIndex) = fisherZ;
end
assert(all(timepoints == timepoints(1)), ...
    'COMPASS:PaperFigures:SubjectFNCTimepoints', ...
    'Participant time-course files do not all have the same length.');
end

function Timecourses = load_subject_timecourses(file,componentCount)
raw = squeeze(double(niftiread(file)));
assert(ismatrix(raw) && ~isvector(raw), ...
    'COMPASS:PaperFigures:SubjectTimecourseDimensions', ...
    'Subject GIFT time courses must be a two-dimensional matrix: %s',file);
if size(raw,2) == componentCount
    Timecourses = raw;
elseif size(raw,1) == componentCount
    Timecourses = raw';
else
    error('COMPASS:PaperFigures:SubjectTimecourseComponentCount', ...
        ['Neither dimension of %s equals the expected %d constrained ' ...
         'networks; received %s.'],file,componentCount,mat2str(size(raw)));
end
assert(size(Timecourses,1) >= 20 && all(isfinite(Timecourses),'all'), ...
    'COMPASS:PaperFigures:SubjectTimecourseContent', ...
    'Subject time courses are too short or contain nonfinite values: %s',file);
end
