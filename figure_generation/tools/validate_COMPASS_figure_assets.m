function audit = validate_COMPASS_figure_assets(options)
%VALIDATE_COMPASS_FIGURE_ASSETS Verify curated, non-generated source files.
%   Curated assets include editable overview artwork and exact GIFT exports
%   used by hybrid manuscript figures. Their stored hashes make accidental
%   replacement or silent image editing visible.

arguments
    options.ThrowOnFailure (1,1) logical = true
end

paths = make_COMPASS_figure_paths();
manifestFile = paths.SourceAssetManifest;
assert(isfile(manifestFile), ...
    'COMPASS:PaperFigures:MissingAssetManifest', ...
    'Source-asset manifest was not found: %s',manifestFile);

manifest = readtable(manifestFile,"TextType","string", ...
    'VariableNamingRule','preserve');
required = ["AssetFile","Role","Bytes","SHA256","Provenance"];
assert(all(ismember(required,string(manifest.Properties.VariableNames))), ...
    'COMPASS:PaperFigures:InvalidAssetManifest', ...
    'Source-asset manifest does not contain the required columns.');

assetCount = height(manifest);
resolvedFile = strings(assetCount,1);
exists = false(assetCount,1);
bytesMatch = false(assetCount,1);
hashMatch = false(assetCount,1);
observedBytes = nan(assetCount,1);
observedHash = strings(assetCount,1);
for row = 1:assetCount
    resolvedFile(row) = fullfile(paths.FigureRoot, ...
        replace(manifest.AssetFile(row),"/",filesep));
    exists(row) = isfile(resolvedFile(row));
    if ~exists(row)
        continue
    end
    information = dir(resolvedFile(row));
    observedBytes(row) = information.bytes;
    observedHash(row) = COMPASS_sha256_file(resolvedFile(row));
    bytesMatch(row) = observedBytes(row) == double(manifest.Bytes(row));
    hashMatch(row) = strcmpi(observedHash(row),manifest.SHA256(row));
end

audit = table(manifest.AssetFile,manifest.Role,resolvedFile,exists, ...
    double(manifest.Bytes),observedBytes,bytesMatch,manifest.SHA256, ...
    observedHash,hashMatch,manifest.Provenance, ...
    'VariableNames',{'AssetFile','Role','ResolvedFile','Exists', ...
    'ExpectedBytes','ObservedBytes','BytesMatch','ExpectedSHA256', ...
    'ObservedSHA256','HashMatch','Provenance'});

failed = ~audit.Exists | ~audit.BytesMatch | ~audit.HashMatch;
if options.ThrowOnFailure && any(failed)
    error('COMPASS:PaperFigures:AssetValidationFailed', ...
        '%d curated figure asset(s) are missing or differ from the manifest.', ...
        nnz(failed));
end
end
