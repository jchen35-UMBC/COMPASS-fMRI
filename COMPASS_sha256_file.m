function digest = COMPASS_sha256_file(fileName)
%COMPASS_SHA256_FILE Return a lowercase SHA-256 digest for one file.

arguments
    fileName (1,1) string
end
if ~isfile(fileName)
    error('COMPASS:HashInputMissing','Cannot hash missing file: %s',fileName);
end

% Feed only bytes actually returned by FREAD into the digest.  Passing a
% MATLAB array as the destination of Java InputStream.read does not update
% that MATLAB array reliably, so hashing through that route can silently
% produce the digest of an all-zero buffer.
fid = fopen(fileName,'rb');
if fid < 0
    error('COMPASS:HashInputOpenFailed','Cannot open file for hashing: %s',fileName);
end
cleanup = onCleanup(@() fclose(fid));
md = java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes = fread(fid,1024*1024,'*uint8');
    if isempty(bytes)
        break;
    end
    md.update(typecast(bytes,'int8'));
end
raw = typecast(md.digest(),'uint8');
digest = lower(string(reshape(dec2hex(raw,2).',1,[])));
clear cleanup;
end
