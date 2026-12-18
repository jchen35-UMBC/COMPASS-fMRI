function Outputs = run_COMPASS_domain_assignment_figure_suite(COMPASS,options)
%RUN_COMPASS_DOMAIN_ASSIGNMENT_FIGURE_SUITE Generate three domain figures.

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
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_2");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

Data = collect_COMPASS_domain_assignment_figure_data(COMPASS);
writetable(Data.Counts,fullfile(dataDirectory, ...
    "expanded_domain_priority_counts.csv"));
writetable(Data.RunSummary,fullfile(dataDirectory, ...
    "expanded_domain_run_summary.csv"));
save(fullfile(dataDirectory,"COMPASS_domain_assignment_figure_data.mat"), ...
    'Data');

Figures = plot_COMPASS_domain_assignment_figures( ...
    Data,Visible=options.Visible);
datasetNames = Data.DatasetOrder;
FigureFiles = struct();
manifestRows = cell(numel(datasetNames)*3,4);
manifestIndex = 0;
for k = 1:numel(datasetNames)
    dataset = datasetNames(k);
    stem = "COMPASS_" + dataset + ...
        "_Allen_style_domain_membership";
    files = export_COMPASS_figure(Figures.(char(dataset)), ...
        figureDirectory,stem,PNGResolution=options.PNGResolution, ...
        SaveFIG=options.SaveFIG);
    FigureFiles.(char(dataset)) = files;
    for q = 1:numel(files)
        [~,~,extension] = fileparts(files(q));
        manifestIndex = manifestIndex + 1;
        manifestRows(manifestIndex,:) = {dataset,"standalone", ...
            upper(erase(string(extension),".")),string(files(q))};
    end
end
manifestRows = manifestRows(1:manifestIndex,:);
Manifest = cell2table(manifestRows,'VariableNames', ...
    {'Dataset','Use','Format','File'});
writetable(Manifest,fullfile(dataDirectory,"figure_export_manifest.csv"));

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.Data = Data;
Outputs.Figures = Figures;
Outputs.FigureFiles = FigureFiles;
Outputs.Manifest = Manifest;

fprintf('\nCOMPASS Results Subsection 2 figure suite complete\n');
fprintf('  Three domain figures: %s\n',figureDirectory);
fprintf('  Source tables and manifest: %s\n',dataDirectory);
end
