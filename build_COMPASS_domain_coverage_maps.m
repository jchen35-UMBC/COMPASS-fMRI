function Coverage = build_COMPASS_domain_coverage_maps(R, analysisMask, opts)
%BUILD_COMPASS_DOMAIN_COVERAGE_MAPS Build one thresholded map per domain.
%
% Each selected ICA component is standardized independently inside the
% analysis mask. A voxel is active when abs(z) is above opts.ZThreshold.
% The component-level active maps are then merged within each functional
% domain by union, as specified in the manuscript.
%
% Required R fields:
%   ic_data
%   func_mask
%   FunctionalDomainAssignment.LongTable
%
% Important option:
%   ZThreshold          1.96 by default; activity is abs(z) > threshold
%
% Output Coverage.MergedSupport is a logical X-by-Y-by-Z-by-domain array.

if nargin < 2 || isempty(analysisMask)
    analysisMask = [];
end
if nargin < 3 || isempty(opts)
    opts = struct();
end
opts = set_defaults(opts);

X = force_component_last(R.ic_data, expected_component_count(R));
spatialSize = size(X,1:3);
functionalMask = get_functional_mask(R, spatialSize);

if isempty(analysisMask)
    mask = functionalMask;
else
    analysisMask = logical(squeeze(analysisMask));
    if ~isequal(size(analysisMask), spatialSize)
        error('COMPASS:CoverageMaskSizeMismatch', ...
            'analysisMask dimensions do not match the component maps.');
    end
    mask = functionalMask & analysisMask;
end
if nnz(mask) < opts.MinFiniteVoxels
    error('COMPASS:CoverageMaskTooSmall', ...
        'The effective analysis mask contains only %d voxels.',nnz(mask));
end

T = get_assignment_table(R);
keepColumn = 'Included';
if ~ismember(keepColumn,T.Properties.VariableNames)
    error('COMPASS:MissingAssignmentColumn', ...
        'FunctionalDomainAssignment.LongTable is missing %s.',keepColumn);
end

domainOrder = string(opts.DomainOrder(:));
domainAbbrev = string(opts.DomainAbbrev(:));
nDomains = numel(domainOrder);
if numel(domainAbbrev) ~= nDomains
    error('DomainOrder and DomainAbbrev must have the same length.');
end

MergedSupport = false([spatialSize nDomains]);

Domain = domainOrder;
Abbrev = domainAbbrev;
SelectedICs = strings(nDomains,1);
UsedICs = strings(nDomains,1);
NumICsSelected = zeros(nDomains,1);
NumICsUsed = zeros(nDomains,1);
ActiveVoxels = zeros(nDomains,1);
CoverageFractionOfMask = zeros(nDomains,1);

for d = 1:nDomains
    componentIDs = assigned_components(T,domainOrder(d),domainAbbrev(d),keepColumn);
    componentIDs = unique(round(double(componentIDs(:)')),'stable');
    componentIDs = componentIDs(componentIDs >= 1 & componentIDs <= size(X,4));
    NumICsSelected(d) = numel(componentIDs);
    SelectedICs(d) = join_ids(componentIDs);

    merged = false(spatialSize);
    used = zeros(1,0);
    for k = 1:numel(componentIDs)
        c = componentIDs(k);
        [active,ok] = component_active_map(X(:,:,:,c),mask,opts);
        if ~ok
            continue
        end
        merged = merged | active;
        used(end+1) = c; %#ok<AGROW>
    end

    nUsed = numel(used);
    NumICsUsed(d) = nUsed;
    UsedICs(d) = join_ids(used);
    if nUsed > 0
        merged = merged & mask;
        MergedSupport(:,:,:,d) = merged;
        ActiveVoxels(d) = nnz(merged);
        CoverageFractionOfMask(d) = ActiveVoxels(d) / nnz(mask);
    end
end

DomainTable = table(Domain,Abbrev,NumICsSelected,NumICsUsed, ...
    SelectedICs,UsedICs,ActiveVoxels,CoverageFractionOfMask);

Coverage = struct();
Coverage.ResultsPrefix = get_run_name(R);
Coverage.AnalysisMask = mask;
Coverage.AnalysisMaskVoxelCount = nnz(mask);
Coverage.DomainOrder = domainOrder;
Coverage.DomainAbbrev = domainAbbrev;
Coverage.DomainTable = DomainTable;
Coverage.MergedSupport = MergedSupport;
Coverage.Options = opts;

if opts.Verbose
    fprintf('\nCOMPASS DOMAIN COVERAGE MAPS: %s\n',Coverage.ResultsPrefix);
    fprintf('Analysis set: expanded (%s)\n',keepColumn);
    fprintf('Component activity: abs(z) > %.4g\n',opts.ZThreshold);
    fprintf('Domain merge: union\n');
    fprintf('Analysis-mask voxels: %d\n',nnz(mask));
    disp(DomainTable(:,{'Domain','NumICsUsed','ActiveVoxels','CoverageFractionOfMask'}));
end
end

function opts = set_defaults(opts)
opts = set_default(opts,'ZThreshold',1.96);
opts = set_default(opts,'MinFiniteVoxels',5);
opts = set_default(opts,'Verbose',false);
opts = set_default(opts,'DomainOrder',[ ...
    "Subcortical","Auditory","Sensorimotor","Visual", ...
    "Cognitive Control","Default Mode","Cerebellar"]);
opts = set_default(opts,'DomainAbbrev',["SC","AU","SM","VI","CC","DM","CB"]);

if ~isscalar(opts.ZThreshold) || ~isfinite(opts.ZThreshold) || opts.ZThreshold < 0
    error('ZThreshold must be a finite nonnegative scalar.');
end
end

function S = set_default(S,field,value)
if ~isfield(S,field) || isempty(S.(field)); S.(field) = value; end
end

function [active,ok] = component_active_map(volume,mask,opts)
values = double(volume(mask));
finite = isfinite(values);
ok = nnz(finite) >= opts.MinFiniteVoxels;
active = false(size(mask));
if ~ok
    return
end
mu = mean(values(finite));
sd = std(values(finite),0);
if ~isfinite(sd) || sd <= eps
    ok = false;
    return
end
z = zeros(size(values));
z(finite) = (values(finite) - mu) ./ sd;
isActive = abs(z) > opts.ZThreshold;
active(mask) = isActive;
active = active & mask;
end

function ids = assigned_components(T,domain,abbrev,keepColumn)
keep = logical(T.(keepColumn));
if ismember('Domain',T.Properties.VariableNames)
    rows = keep & string(T.Domain) == domain;
elseif ismember('Abbrev',T.Properties.VariableNames)
    rows = keep & string(T.Abbrev) == abbrev;
else
    error('Assignment table must contain Domain or Abbrev.');
end
ids = double(T.IC(rows));
end

function T = get_assignment_table(R)
if ~isfield(R,'FunctionalDomainAssignment') || ...
        ~isfield(R.FunctionalDomainAssignment,'LongTable') || ...
        ~istable(R.FunctionalDomainAssignment.LongTable)
    error(['R.FunctionalDomainAssignment.LongTable is missing. Run the ' ...
        'Driver functional-domain assignment section first.']);
end
T = R.FunctionalDomainAssignment.LongTable;
if ~ismember('IC',T.Properties.VariableNames)
    error('FunctionalDomainAssignment.LongTable must contain IC.');
end
end

function mask = get_functional_mask(R,spatialSize)
if isfield(R,'func_mask') && ~isempty(R.func_mask)
    mask = logical(squeeze(R.func_mask));
else
    mask = true(spatialSize);
end
if ~isequal(size(mask),spatialSize)
    error('R.func_mask dimensions do not match R.ic_data.');
end
end

function n = expected_component_count(R)
n = [];
if isfield(R,'ComponentPriorityTable') && istable(R.ComponentPriorityTable)
    if ismember('IC',R.ComponentPriorityTable.Properties.VariableNames)
        n = max(double(R.ComponentPriorityTable.IC));
    else
        n = height(R.ComponentPriorityTable);
    end
elseif isfield(R,'FunctionalDomainAssignment') && ...
        isfield(R.FunctionalDomainAssignment,'WideTable') && ...
        istable(R.FunctionalDomainAssignment.WideTable) && ...
        ismember('IC',R.FunctionalDomainAssignment.WideTable.Properties.VariableNames)
    n = max(double(R.FunctionalDomainAssignment.WideTable.IC));
end
end

function X = force_component_last(X,expectedN)
if ndims(X) ~= 4
    error('R.ic_data must be four-dimensional.');
end
if ~isempty(expectedN)
    if size(X,4) == expectedN
        return
    elseif size(X,1) == expectedN
        X = permute(X,[2 3 4 1]);
        return
    end
end
end

function name = get_run_name(R)
fields = {'ResultsPrefix','Name','name'};
name = "COMPASS";
for k = 1:numel(fields)
    if isfield(R,fields{k}) && ~isempty(R.(fields{k}))
        name = string(R.(fields{k}));
        return
    end
end
end

function value = join_ids(ids)
if isempty(ids); value = ""; else; value = strjoin(string(ids(:).'),","); end
end
