function Outputs = run_COMPASS_figure_suite(COMPASS,options)
%RUN_COMPASS_FIGURE_SUITE Generate three standalone characterization charts.
% This function reads current saved COMPASS results when COMPASS is empty.
% It performs no scientific recomputation and does not modify source files.

arguments
    COMPASS struct = struct()
    options.OutputRoot (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);

if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_1");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
ensure_directories([figureDirectory,dataDirectory]);

Data = collect_COMPASS_characterization_figure_data(COMPASS);
writetable(Data.RunTable,fullfile(dataDirectory,"source_runs.csv"));
writetable(Data.PriorityTable, ...
    fullfile(dataDirectory,"priority_class_counts.csv"));
writetable(Data.TissueTierTable, ...
    fullfile(dataDirectory,"tissue_tier_counts.csv"));
writetable(Data.SpatialTierTable, ...
    fullfile(dataDirectory,"spatial_tier_counts.csv"));
writetable(Data.TemporalTierTable, ...
    fullfile(dataDirectory,"temporal_tier_counts.csv"));
writetable(Data.AnatomyTable, ...
    fullfile(dataDirectory,"dominant_anatomy_counts.csv"));
save(fullfile(dataDirectory,"COMPASS_characterization_figure_data.mat"), ...
    'Data');

manifestRows = cell(0,4);
Figures = ...
    plot_COMPASS_characterization_figures( ...
    Data,Visible=options.Visible);
figureNames = ["Priority","Pillars","Anatomy"];
figureStems = ["COMPASS_priority_class_distribution", ...
    "COMPASS_pillar_tier_distributions", ...
    "COMPASS_dominant_anatomical_region"];
FigureFiles = struct();
for k = 1:numel(figureNames)
    name = figureNames(k);
    files = export_COMPASS_figure(Figures.(name), ...
        figureDirectory,figureStems(k), ...
        PNGResolution=options.PNGResolution,SaveFIG=options.SaveFIG);
    FigureFiles.(name) = files;
    manifestRows = append_manifest(manifestRows,"standalone",name,files);
end

Manifest = cell2table(manifestRows,'VariableNames', ...
    {'Use','Figure','Format','File'});
writetable(Manifest,fullfile(dataDirectory,"figure_export_manifest.csv"));

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.Data = Data;
Outputs.Manifest = Manifest;
Outputs.Figures = Figures;
Outputs.FigureFiles = FigureFiles;

fprintf('\nCOMPASS figure suite complete\n');
fprintf('  Three standalone figures: %s\n',figureDirectory);
fprintf('  Source tables and manifest: %s\n',dataDirectory);
end

function ensure_directories(paths)
for k = 1:numel(paths)
    if ~isfolder(paths(k))
        mkdir(paths(k));
    end
end
end

function rows = append_manifest(rows,useName,figureName,files)
for k = 1:numel(files)
    [~,~,extension] = fileparts(files(k));
    rows(end+1,:) = {string(useName),string(figureName), ...
        upper(erase(string(extension),".")),string(files(k))}; %#ok<AGROW>
end
end
