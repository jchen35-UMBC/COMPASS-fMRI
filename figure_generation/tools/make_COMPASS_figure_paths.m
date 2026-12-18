function paths = make_COMPASS_figure_paths()
%MAKE_COMPASS_FIGURE_PATHS Return canonical figure source and asset paths.

toolDirectory = string(fileparts(mfilename('fullpath')));
figureRoot = string(fileparts(toolDirectory));
paths = setup_COMPASS_figure_generation(figureRoot);
paths.ProvenanceManifest = fullfile( ...
    paths.AssetRoot,"figure_provenance.csv");
paths.SourceAssetManifest = fullfile( ...
    paths.AssetRoot,"source_asset_manifest.csv");
end
