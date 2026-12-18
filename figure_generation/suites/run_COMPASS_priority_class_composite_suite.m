function Outputs = run_COMPASS_priority_class_composite_suite(options)
%RUN_COMPASS_PRIORITY_CLASS_COMPOSITE_SUITE Build the priority-class figure.
%   The distribution is generated from saved characterization results. Exact
%   GIFT exports for one representative component per class are treated as
%   curated source assets and are never read from a generated-output folder.

arguments
    options.OutputRoot (1,1) string = ""
    options.DataFile (1,1) string = ""
    options.AssetDirectory (1,1) string = ""
    options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double {mustBePositive} = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_1");
end
if strlength(options.DataFile) == 0
    options.DataFile = fullfile(options.OutputRoot,"data", ...
        "COMPASS_characterization_figure_data.mat");
end
if strlength(options.AssetDirectory) == 0
    options.AssetDirectory = fullfile(paths.AssetRoot,"gift_exports", ...
        "priority_class_examples");
end

assert(isfile(options.DataFile), ...
    'COMPASS:PaperFigures:MissingCharacterizationFigureData', ...
    ['Characterization figure data were not found: %s. Run ' ...
     'run_COMPASS_figure_suite first.'],options.DataFile);
assert(isfolder(options.AssetDirectory), ...
    'COMPASS:PaperFigures:MissingPriorityClassAssets', ...
    'Priority-class GIFT exports were not found: %s', ...
    options.AssetDirectory);

figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

loaded = load(options.DataFile,"Data");
fig = plot_COMPASS_priority_with_representatives( ...
    loaded.Data,options.AssetDirectory,Visible=options.Visible, ...
    ViewMode="orthogonal");
files = export_COMPASS_figure(fig,figureDirectory, ...
    "COMPASS_priority_class_distribution_sc", ...
    PNGResolution=options.PNGResolution,SaveFIG=options.SaveFIG);

formats = strings(numel(files),1);
for fileIndex = 1:numel(files)
    [~,~,extension] = fileparts(files(fileIndex));
    formats(fileIndex) = upper(erase(string(extension),"."));
end
Manifest = table(repmat("PriorityClassComposite",numel(files),1), ...
    formats,string(files(:)), ...
    repmat("MATLAB + curated GIFT assets",numel(files),1), ...
    'VariableNames',{'Figure','Format','File','GenerationClass'});
writetable(Manifest,fullfile(dataDirectory, ...
    "priority_class_composite_export_manifest.csv"));

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.AssetDirectory = options.AssetDirectory;
Outputs.FigureFiles = files;
Outputs.Manifest = Manifest;

fprintf('\nCOMPASS priority-class composite complete\n');
fprintf('  Figure: %s\n',figureDirectory);
fprintf('  Curated source panels: %s\n',options.AssetDirectory);
end
