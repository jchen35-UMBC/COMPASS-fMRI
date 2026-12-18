function Reference = load_Neuromark_reference( ...
    niftiFile,membershipFile,gridReferenceFile,opts)
%LOAD_NEUROMARK_REFERENCE Load and validate the 53 NeuroMark templates.
%
% This loader deliberately treats the fourth NIfTI dimension as the
% component dimension. It never searches for an arbitrary dimension whose
% length happens to equal 53, because the current template image has size
% 53-by-63-by-52-by-53.
%
% The supplied membership file is treated as the authoritative NeuroMark
% domain assignment. No COMPASS domain reassignment is performed.

arguments
    niftiFile (1,1) string
    membershipFile (1,1) string
    gridReferenceFile (1,1) string = ""
    opts (1,1) struct = struct()
end

opts = set_defaults(opts);

if ~isfile(niftiFile)
    error('COMPASS:MissingNeuromarkNifti', ...
        'NeuroMark NIfTI not found: %s',niftiFile);
end
if ~isfile(membershipFile)
    error('COMPASS:MissingNeuromarkMembership', ...
        'NeuroMark membership file not found: %s',membershipFile);
end

info = niftiinfo(char(niftiFile));
raw = niftiread(info);
imageSize = size(raw);
if ndims(raw) ~= 4
    error('COMPASS:NeuromarkNotFourDimensional', ...
        'Expected a four-dimensional NeuroMark image; found size %s.', ...
        mat2str(imageSize));
end

spatialSize = imageSize(1:3);
nComponents = imageSize(4);
if nComponents ~= opts.ExpectedComponents
    error('COMPASS:NeuromarkComponentDimension', ...
        ['Expected %d NeuroMark components in NIfTI dimension 4, but ' ...
         'found %d. Image size is %s.'], ...
        opts.ExpectedComponents,nComponents,mat2str(imageSize));
end

MembershipTable = parse_membership_file( ...
    membershipFile,nComponents,opts.DomainOrder,opts.DomainAbbrev);

% MATLAB returns the stored integer values for this NIfTI. Apply the NIfTI
% linear scaling before retaining the maps. The subsequent within-mask
% z-score is invariant to this positive linear scaling, but applying it
% keeps the loaded values faithful to the header.
X = double(raw);
scale = double(info.MultiplicativeScaling);
offset = double(info.AdditiveOffset);
if isfinite(scale) && scale ~= 0
    X = X .* scale;
    if isfinite(offset) && offset ~= 0
        X = X + offset;
    end
end
X = single(X);

finiteAll = all(isfinite(X),4);
IntrinsicSupportAny = finiteAll & any(X ~= 0,4);
IntrinsicSupportAll = finiteAll & all(X ~= 0,4);
if nnz(IntrinsicSupportAny) < opts.MinSupportVoxels
    error('COMPASS:NeuromarkSupportTooSmall', ...
        'NeuroMark intrinsic support contains only %d voxels.', ...
        nnz(IntrinsicSupportAny));
end

nonzeroPerComponent = zeros(nComponents,1);
finitePerComponent = zeros(nComponents,1);
standardDeviation = zeros(nComponents,1);
for c = 1:nComponents
    volume = double(X(:,:,:,c));
    finite = isfinite(volume);
    finitePerComponent(c) = nnz(finite);
    nonzeroPerComponent(c) = nnz(finite & volume ~= 0);
    values = volume(IntrinsicSupportAny & finite);
    standardDeviation(c) = std(values,0);
end
if any(~isfinite(standardDeviation) | standardDeviation <= eps)
    bad = find(~isfinite(standardDeviation) | standardDeviation <= eps);
    error('COMPASS:NeuromarkZeroVariance', ...
        'NeuroMark components have zero or invalid variance: %s', ...
        strjoin(string(bad),','));
end

affineDifference = NaN;
pixelDimensionDifference = NaN;
if strlength(gridReferenceFile) > 0
    if ~isfile(gridReferenceFile)
        error('COMPASS:MissingGridReference', ...
            'Grid-reference NIfTI not found: %s',gridReferenceFile);
    end
    gridInfo = niftiinfo(char(gridReferenceFile));
    gridSize = double(gridInfo.ImageSize(1:3));
    if ~isequal(double(spatialSize),gridSize)
        error('COMPASS:NeuromarkGridSizeMismatch', ...
            ['NeuroMark spatial size %s does not match grid-reference ' ...
             'size %s.'],mat2str(spatialSize),mat2str(gridSize));
    end
    affineDifference = max(abs( ...
        double(info.Transform.T(:)) - double(gridInfo.Transform.T(:))));
    if affineDifference > opts.AffineTolerance
        error('COMPASS:NeuromarkAffineMismatch', ...
            ['NeuroMark and grid-reference affines differ by %.12g, ' ...
             'exceeding the %.12g tolerance.'], ...
            affineDifference,opts.AffineTolerance);
    end
    pixelDimensionDifference = max(abs( ...
        double(info.PixelDimensions(1:3)) - ...
        double(gridInfo.PixelDimensions(1:3))));
    if pixelDimensionDifference > opts.PixelDimensionTolerance
        error('COMPASS:NeuromarkVoxelSizeMismatch', ...
            ['NeuroMark and grid-reference voxel dimensions differ by ' ...
             '%.12g, exceeding the %.12g tolerance.'], ...
            pixelDimensionDifference,opts.PixelDimensionTolerance);
    end
end

componentAudit = table((1:nComponents)',finitePerComponent, ...
    nonzeroPerComponent,standardDeviation, ...
    'VariableNames',{'IC','FiniteVoxels','NonzeroVoxels','SpatialStandardDeviation'});

gridAudit = table( ...
    string(mat2str(spatialSize)),nComponents,4, ...
    string(mat2str(double(info.PixelDimensions(1:3)))), ...
    affineDifference,pixelDimensionDifference, ...
    nnz(IntrinsicSupportAny),nnz(IntrinsicSupportAll), ...
    'VariableNames',{'SpatialSize','NumComponents','ComponentDimension', ...
    'PixelDimensions','MaxAffineDifference','MaxPixelDimensionDifference', ...
    'AnyNonzeroSupportVoxels','AllNonzeroSupportVoxels'});

Reference = struct();
Reference.Name = "Neuromark_53";
Reference.NiftiFile = niftiFile;
Reference.MembershipFile = membershipFile;
Reference.GridReferenceFile = gridReferenceFile;
Reference.NiftiInfo = info;
Reference.SpatialSize = spatialSize;
Reference.NumComponents = nComponents;
Reference.ComponentDimension = 4;
Reference.ic_data = X;
Reference.IntrinsicSupportAny = IntrinsicSupportAny;
Reference.IntrinsicSupportAll = IntrinsicSupportAll;
Reference.MembershipTable = MembershipTable;
Reference.DomainOrder = string(opts.DomainOrder(:));
Reference.DomainAbbrev = string(opts.DomainAbbrev(:));
Reference.ComponentAudit = componentAudit;
Reference.GridAudit = gridAudit;
Reference.Options = opts;
end

function T = parse_membership_file(file,nComponents,domainOrder,domainAbbrev)
lines = strip(readlines(file));
lines = lines(strlength(lines) > 0);
lines = lines(~startsWith(lines,"#") & ~startsWith(lines,"%"));

allIC = zeros(0,1);
allDomain = strings(0,1);
allAbbrev = strings(0,1);
for k = 1:numel(lines)
    tokens = strip(split(lines(k),","));
    if numel(tokens) < 2
        error('COMPASS:InvalidNeuromarkMembershipLine', ...
            'Invalid membership line %d: %s',k,lines(k));
    end
    abbrev = upper(tokens(1));
    domainIndex = find(upper(string(domainAbbrev)) == abbrev,1);
    if isempty(domainIndex)
        error('COMPASS:UnknownNeuromarkDomain', ...
            'Unknown NeuroMark domain abbreviation on line %d: %s', ...
            k,abbrev);
    end
    ids = str2double(tokens(2:end));
    if any(~isfinite(ids)) || any(ids ~= round(ids))
        error('COMPASS:InvalidNeuromarkComponentID', ...
            'Invalid component ID on membership line %d.',k);
    end
    ids = round(ids(:));
    allIC = [allIC; ids]; %#ok<AGROW>
    allDomain = [allDomain; repmat(string(domainOrder(domainIndex)),numel(ids),1)]; %#ok<AGROW>
    allAbbrev = [allAbbrev; repmat(string(domainAbbrev(domainIndex)),numel(ids),1)]; %#ok<AGROW>
end

if numel(allIC) ~= nComponents || ...
        ~isequal(sort(allIC),(1:nComponents)') || numel(unique(allIC)) ~= nComponents
    error('COMPASS:InvalidNeuromarkMembershipCoverage', ...
        ['The membership file must contain every component ID from 1 ' ...
         'through %d exactly once.'],nComponents);
end

[IC,order] = sort(allIC);
Domain = allDomain(order);
Abbrev = allAbbrev(order);
NeuromarkMember = true(nComponents,1);
T = table(IC,Domain,Abbrev,NeuromarkMember);
end

function opts = set_defaults(opts)
opts = set_default(opts,'ExpectedComponents',53);
opts = set_default(opts,'AffineTolerance',1e-6);
opts = set_default(opts,'PixelDimensionTolerance',1e-6);
opts = set_default(opts,'MinSupportVoxels',5);
opts = set_default(opts,'DomainOrder',[ ...
    "Subcortical","Auditory","Sensorimotor","Visual", ...
    "Cognitive Control","Default Mode","Cerebellar"]);
opts = set_default(opts,'DomainAbbrev',["SC","AU","SM","VI","CC","DM","CB"]);
end

function S = set_default(S,field,value)
if ~isfield(S,field) || isempty(S.(field)); S.(field) = value; end
end
