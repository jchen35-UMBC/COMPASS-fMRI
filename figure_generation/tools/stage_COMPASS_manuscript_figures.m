function staging = stage_COMPASS_manuscript_figures(manuscriptFile,options)
%STAGE_COMPASS_MANUSCRIPT_FIGURES Copy registered finals beside a TeX file.
%   Existing destination files are left untouched unless Overwrite is true.
%   The staging manifest records the source, destination, and hash of every
%   figure so the submitted image set can be audited independently.

arguments
    manuscriptFile (1,1) string
    options.DestinationDirectory (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

if strlength(options.DestinationDirectory) == 0
    options.DestinationDirectory = string(fileparts(manuscriptFile));
end
if ~isfolder(options.DestinationDirectory)
    mkdir(options.DestinationDirectory);
end

report = validate_COMPASS_manuscript_figures(manuscriptFile, ...
    RequireFinalFiles=true,VerifyCuratedAssets=true,ThrowOnFailure=true);
copied = false(height(report),1);
unchanged = false(height(report),1);
destinationFile = strings(height(report),1);
sourceHash = strings(height(report),1);
destinationHash = strings(height(report),1);
for row = 1:height(report)
    destinationFile(row) = fullfile(options.DestinationDirectory, ...
        report.ManuscriptFile(row));
    sourceHash(row) = COMPASS_sha256_file(report.SourceFile(row));
    if isfile(destinationFile(row))
        destinationHash(row) = COMPASS_sha256_file(destinationFile(row));
        unchanged(row) = strcmpi(sourceHash(row),destinationHash(row));
        if unchanged(row)
            continue
        end
        if ~options.Overwrite
            error('COMPASS:PaperFigures:StagingConflict', ...
                ['Destination exists with different content: %s. ' ...
                 'Set Overwrite=true only after reviewing the difference.'], ...
                destinationFile(row));
        end
    end
    copyfile(report.SourceFile(row),destinationFile(row),'f');
    copied(row) = true;
    destinationHash(row) = COMPASS_sha256_file(destinationFile(row));
end

staging = table(report.ManuscriptFile,report.GenerationClass, ...
    report.SourceFile,destinationFile,copied,unchanged,sourceHash, ...
    destinationHash, ...
    'VariableNames',{'ManuscriptFile','GenerationClass','SourceFile', ...
    'DestinationFile','Copied','AlreadyCurrent','SourceSHA256', ...
    'DestinationSHA256'});
writetable(staging,fullfile(options.DestinationDirectory, ...
    "COMPASS_manuscript_figure_staging_manifest.csv"));
end
