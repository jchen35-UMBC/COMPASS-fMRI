function copiedFiles = copy_COMPASS_curated_figure_assets( ...
        assetSubdirectory,destinationDirectory,filePattern)
%COPY_COMPASS_CURATED_FIGURE_ASSETS Stage exact assets into generated output.

arguments
    assetSubdirectory (1,1) string
    destinationDirectory (1,1) string
    filePattern (1,1) string = "*.png"
end

paths = make_COMPASS_figure_paths();
sourceDirectory = fullfile(paths.AssetRoot, ...
    replace(assetSubdirectory,"/",filesep));
assert(isfolder(sourceDirectory), ...
    'COMPASS:PaperFigures:MissingCuratedAssetDirectory', ...
    'Curated figure asset directory was not found: %s',sourceDirectory);
if ~isfolder(destinationDirectory), mkdir(destinationDirectory); end

files = dir(fullfile(sourceDirectory,filePattern));
assert(~isempty(files), ...
    'COMPASS:PaperFigures:MissingCuratedAssets', ...
    'No curated assets matching %s were found in %s.', ...
    filePattern,sourceDirectory);
copiedFiles = strings(numel(files),1);
for fileIndex = 1:numel(files)
    sourceFile = fullfile(files(fileIndex).folder,files(fileIndex).name);
    destinationFile = fullfile(destinationDirectory,files(fileIndex).name);
    copyfile(sourceFile,destinationFile,'f');
    copiedFiles(fileIndex) = destinationFile;
end
end
