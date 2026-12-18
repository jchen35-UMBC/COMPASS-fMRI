function Report = validate_COMPASS_paper_source_data(options)
%VALIDATE_COMPASS_PAPER_SOURCE_DATA Verify the frozen figure-input package.

arguments
    options.SourceDataRoot (1,1) string = ""
    options.ManifestFile (1,1) string = ""
end

replicationRoot = string(fileparts(mfilename('fullpath')));
suiteRoot = string(fileparts(replicationRoot));
addpath(char(suiteRoot));
if strlength(options.SourceDataRoot) == 0
    options.SourceDataRoot = fullfile(replicationRoot,"source_data");
end
if strlength(options.ManifestFile) == 0
    options.ManifestFile = fullfile(replicationRoot, ...
        "source_data_manifest.csv");
end
assert(isfile(options.ManifestFile), ...
    'COMPASS:PaperReplication:MissingManifest', ...
    'Paper source-data manifest was not found: %s',options.ManifestFile);

manifest = readtable(options.ManifestFile,'TextType','string', ...
    'Delimiter',',','VariableNamingRule','preserve');
required = ["File","Bytes","SHA256"];
assert(all(ismember(required,string(manifest.Properties.VariableNames))), ...
    'COMPASS:PaperReplication:InvalidManifest', ...
    'Paper source-data manifest has missing columns.');

resolvedFile = fullfile(options.SourceDataRoot,manifest.File);
exists = isfile(resolvedFile);
observedBytes = nan(height(manifest),1);
observedHash = strings(height(manifest),1);
for row = 1:height(manifest)
    if ~exists(row), continue; end
    information = dir(resolvedFile(row));
    observedBytes(row) = information.bytes;
    observedHash(row) = COMPASS_sha256_file(resolvedFile(row));
end
bytesMatch = exists & observedBytes == manifest.Bytes;
hashMatch = exists & strcmpi(observedHash,manifest.SHA256);
Report = table(manifest.File,resolvedFile,exists,manifest.Bytes, ...
    observedBytes,bytesMatch,manifest.SHA256,observedHash,hashMatch, ...
    'VariableNames',{'File','ResolvedFile','Exists','ExpectedBytes', ...
    'ObservedBytes','BytesMatch','ExpectedSHA256','ObservedSHA256', ...
    'HashMatch'});
assert(all(Report.Exists & Report.BytesMatch & Report.HashMatch), ...
    'COMPASS:PaperReplication:SourceDataValidationFailed', ...
    'One or more frozen paper source-data files are missing or changed.');
end
