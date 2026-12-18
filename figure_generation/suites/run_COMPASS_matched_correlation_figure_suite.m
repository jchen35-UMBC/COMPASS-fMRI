function Outputs = run_COMPASS_matched_correlation_figure_suite(options)
%RUN_COMPASS_MATCHED_CORRELATION_FIGURE_SUITE Export two match figures.

arguments
    options.OutputRoot (1,1) string = ""
    options.ReproducibilityFile (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_3a");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

Data = collect_COMPASS_matched_correlation_figure_data( ...
    ReproducibilityFile=options.ReproducibilityFile);
medianImageDirectory = fullfile(figureDirectory,"median_pair_maps");
Data.MedianPairs = prepare_COMPASS_median_pair_images( ...
    Data,medianImageDirectory);
writetable(Data.Assignments,fullfile(dataDirectory, ...
    "hungarian_assigned_correlations.csv"));
writetable(Data.Summary,fullfile(dataDirectory, ...
    "hungarian_primary_comparison_summary.csv"));
writetable(Data.MedianPairs,fullfile(dataDirectory, ...
    "hungarian_median_pair_representatives.csv"));
save(fullfile(dataDirectory, ...
    "COMPASS_matched_correlation_figure_data.mat"),'Data');

Figures = plot_COMPASS_matched_correlation_figures( ...
    Data,Visible=options.Visible);
names = ["WithinDataset","AcrossDataset"];
stems = [ ...
    "COMPASS_within_dataset_Hungarian_matched_abs_r_sc", ...
    "COMPASS_across_dataset_Hungarian_matched_abs_r_sc"];
FigureFiles = struct();
manifestRows = cell(numel(names)*3,4);
manifestIndex = 0;
for k = 1:numel(names)
    files = export_COMPASS_figure(Figures.(char(names(k))), ...
        figureDirectory,stems(k), ...
        PNGResolution=options.PNGResolution,SaveFIG=options.SaveFIG);
    FigureFiles.(char(names(k))) = files;
    for q = 1:numel(files)
        [~,~,extension] = fileparts(files(q));
        manifestIndex = manifestIndex + 1;
        manifestRows(manifestIndex,:) = {names(k),"standalone", ...
            upper(erase(string(extension),".")),string(files(q))};
    end
end
manifestRows = manifestRows(1:manifestIndex,:);
Manifest = cell2table(manifestRows,'VariableNames', ...
    {'Figure','Use','Format','File'});
writetable(Manifest,fullfile(dataDirectory,"figure_export_manifest.csv"));

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.Data = Data;
Outputs.Figures = Figures;
Outputs.FigureFiles = FigureFiles;
Outputs.Manifest = Manifest;

fprintf('\nCOMPASS Results Subsection 3A figure suite complete\n');
fprintf('  Two matched-correlation figures: %s\n',figureDirectory);
fprintf('  Source assignments and summaries: %s\n',dataDirectory);
end
