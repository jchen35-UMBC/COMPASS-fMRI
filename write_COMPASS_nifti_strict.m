function write_COMPASS_nifti_strict( ...
    data, outFile, referenceFile, options)
%WRITE_COMPASS_NIFTI_STRICT Write NIfTI and verify data and affine.
%
% Unlike a permissive export helper, this function never falls back to a
% headerless NIfTI.  A geometry or value mismatch is an error.

arguments
    data {mustBeNumeric}
    outFile (1,1) string
    referenceFile (1,1) string
    options.ForceOverwrite (1,1) logical = false
    options.VerifyRoundTrip (1,1) logical = true
end

if ~isfile(referenceFile)
    error('COMPASS:MissingNiftiReference', ...
        'NIfTI reference does not exist: %s', referenceFile);
end
if isfile(outFile) && ~options.ForceOverwrite
    error('COMPASS:OutputExists', ...
        ['Refusing to overwrite existing perturbation NIfTI:\n%s\n', ...
         'Set Output.ForceOverwrite=true to replace it explicitly.'], ...
        outFile);
end

outDirectory = string(fileparts(outFile));
if strlength(outDirectory) > 0 && ~isfolder(outDirectory)
    mkdir(outDirectory);
end

data = single(data);
data(~isfinite(data)) = 0;

info = niftiinfo(referenceFile);
referenceTransform = double(info.Transform.T);
info = update_header(info, data);

[outDirectoryChar,name,extension] = fileparts(char(outFile));
if isempty(extension)
    extension = '.nii';
    outFile = string(fullfile(outDirectoryChar,[name extension]));
end
tempBase = tempname(outDirectoryChar);
tempFile = string([tempBase extension]);
tempCleanup = onCleanup(@() delete_if_present(tempFile));

niftiwrite(data, tempFile, info, 'Compressed', false);

if options.VerifyRoundTrip
    writtenInfo = niftiinfo(tempFile);
    writtenData = niftiread(writtenInfo);

    if ~isequal(size(writtenData), size(data))
        error('COMPASS:NiftiWriteSizeMismatch', ...
            'Written NIfTI has the wrong dimensions: %s', tempFile);
    end

    affineDifference = max(abs( ...
        double(writtenInfo.Transform.T(:)) - referenceTransform(:)));
    if affineDifference > 1e-6
        error('COMPASS:NiftiWriteAffineMismatch', ...
            'Written NIfTI affine differs from the source by %g.', ...
            affineDifference);
    end

    valueDifference = max(abs( ...
        double(writtenData(:)) - double(data(:))));
    if valueDifference > 1e-5
        error('COMPASS:NiftiWriteValueMismatch', ...
            'Written NIfTI values differ from the source by %g.', ...
            valueDifference);
    end
end

if isfile(outFile)
    if options.ForceOverwrite
        delete(outFile);
    else
        error('COMPASS:OutputExists', ...
            'Output appeared while writing: %s', outFile);
    end
end
[ok,msg] = movefile(tempFile,outFile,'f');
if ~ok
    error('COMPASS:NiftiFinalizeFailed', ...
        'Could not finalize %s: %s', outFile, msg);
end
clear tempCleanup;
end

function info = update_header(info, data)
info.ImageSize = size(data);
info.Datatype = 'single';
if isfield(info,'BitsPerPixel')
    info.BitsPerPixel = 32;
end

if isfield(info,'PixelDimensions')
    pd = double(info.PixelDimensions(:)');
    if numel(pd) < 3
        pd = [pd ones(1,3-numel(pd))];
    end
    if ndims(data) <= 3
        info.PixelDimensions = pd(1:3);
    else
        info.PixelDimensions = [pd(1:3), ones(1,ndims(data)-3)];
    end
end

if isfield(info,'MultiplicativeScaling')
    info.MultiplicativeScaling = 1;
end
if isfield(info,'AdditiveOffset')
    info.AdditiveOffset = 0;
end

vals = double(data(:));
vals = vals(isfinite(vals));
if isfield(info,'DisplayIntensityRange')
    if isempty(vals)
        info.DisplayIntensityRange = [0 1];
    else
        lo = min(vals); hi = max(vals);
        if lo == hi; hi = lo + 1; end
        info.DisplayIntensityRange = [lo hi];
    end
end

if isfield(info,'Raw') && isstruct(info.Raw)
    raw = info.Raw;
    raw.datatype = int16(16); % NIfTI float32
    raw.bitpix = int16(32);
    raw.scl_slope = single(1);
    raw.scl_inter = single(0);
    raw.cal_min = single(min(data(:)));
    raw.cal_max = single(max(data(:)));
    raw.dim(1) = int16(ndims(data));
    sz = size(data);
    raw.dim(2:(1+numel(sz))) = int16(sz);
    if numel(raw.dim) > 1+numel(sz)
        raw.dim((2+numel(sz)):end) = int16(1);
    end
    info.Raw = raw;
end

removeFields = {'Filename','Filemoddate','Filesize'};
for k = 1:numel(removeFields)
    if isfield(info,removeFields{k})
        info = rmfield(info,removeFields{k});
    end
end
end

function delete_if_present(fileName)
if isfile(fileName)
    delete(fileName);
end
end
