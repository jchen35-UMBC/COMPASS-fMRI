function Outputs = run_COMPASS_ablation_sensitivity_figure_suite(options)
%RUN_COMPASS_ABLATION_SENSITIVITY_FIGURE_SUITE Export subsection 4 figure.

arguments
    options.OutputRoot (1,1) string = ""
    options.SummaryFile (1,1) string = ""
    options.TransitionCountsFile (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_4");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

Data = collect_COMPASS_ablation_sensitivity_figure_data( ...
    SummaryFile=options.SummaryFile, ...
    TransitionCountsFile=options.TransitionCountsFile);
writetable(Data.CellTable,fullfile(dataDirectory, ...
    "priority_class_sensitivity_cells.csv"));
writetable(Data.SourceAudit,fullfile(dataDirectory, ...
    "figure_source_audit.csv"));
save(fullfile(dataDirectory, ...
    "COMPASS_ablation_sensitivity_figure_data.mat"),'Data');

Figure = plot_COMPASS_ablation_sensitivity_figure( ...
    Data,Visible=options.Visible);
files = export_COMPASS_figure(Figure,figureDirectory, ...
    "COMPASS_priority_class_threshold_sensitivity", ...
    PNGResolution=options.PNGResolution,SaveFIG=options.SaveFIG);

manifestRows = cell(numel(files),4);
for q = 1:numel(files)
    [~,~,extension] = fileparts(files(q));
    manifestRows(q,:) = {"Threshold sensitivity","standalone", ...
        upper(erase(string(extension),".")),string(files(q))};
end
Manifest = cell2table(manifestRows,'VariableNames', ...
    {'Figure','Use','Format','File'});
writetable(Manifest,fullfile(dataDirectory,"figure_export_manifest.csv"));

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.Data = Data;
Outputs.Figure = Figure;
Outputs.FigureFiles = files;
Outputs.Manifest = Manifest;

fprintf('\nCOMPASS Results Subsection 4 figure suite complete\n');
fprintf('  Priority-class sensitivity matrix: %s\n',figureDirectory);
fprintf('  Exact plotted values: %s\n',dataDirectory);
end
