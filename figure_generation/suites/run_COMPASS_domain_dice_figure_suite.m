function Outputs = run_COMPASS_domain_dice_figure_suite(options)
%RUN_COMPASS_DOMAIN_DICE_FIGURE_SUITE Export merged-domain Dice heatmaps.

arguments
    options.OutputRoot (1,1) string = ""
    options.InternalCoverageFile (1,1) string = ""
    options.NeuromarkCoverageFile (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_3d");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

Data = collect_COMPASS_domain_dice_figure_data( ...
    InternalCoverageFile=options.InternalCoverageFile, ...
    NeuromarkCoverageFile=options.NeuromarkCoverageFile);
writetable(Data.Internal.LongTable,fullfile(dataDirectory, ...
    "internal_COMPASS_domain_dice.csv"));
writetable(Data.Neuromark.LongTable,fullfile(dataDirectory, ...
    "COMPASS_Neuromark_domain_dice.csv"));
writetable(Data.ColumnSummary,fullfile(dataDirectory, ...
    "domain_dice_column_summary.csv"));
writetable(Data.MaskAudit,fullfile(dataDirectory, ...
    "domain_dice_mask_audit.csv"));
save(fullfile(dataDirectory,"COMPASS_domain_dice_figure_data.mat"),'Data');

Figures = plot_COMPASS_domain_dice_heatmaps(Data,Visible=options.Visible);
names = ["Internal","Neuromark"];
stems = ["COMPASS_internal_merged_domain_dice_heatmap", ...
    "COMPASS_Neuromark_merged_domain_dice_heatmap"];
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
        manifestIndex = manifestIndex+1;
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

fprintf('\nCOMPASS Results Subsection 3D figure suite complete\n');
fprintf('  Two merged-domain Dice heatmaps: %s\n',figureDirectory);
fprintf('  Exact Dice tables and mask audit: %s\n',dataDirectory);
end
