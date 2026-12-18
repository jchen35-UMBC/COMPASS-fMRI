function Outputs = run_COMPASS_domain_overlap_figure_suite(options)
%RUN_COMPASS_DOMAIN_OVERLAP_FIGURE_SUITE Export contextual-overlap figures.

arguments
    options.OutputRoot (1,1) string = ""
    options.AgreementFile (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_3c");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

Data = collect_COMPASS_domain_overlap_figure_data( ...
    AgreementFile=options.AgreementFile);
writetable(Data.Comparisons,fullfile(dataDirectory, ...
    "contextual_domain_agreement_by_comparison.csv"));
writetable(Data.SourceSummary,fullfile(dataDirectory, ...
    "matched_characterization_source_summary.csv"));
save(fullfile(dataDirectory, ...
    "COMPASS_domain_overlap_figure_data.mat"),'Data');

Figures = plot_COMPASS_domain_overlap_figures( ...
    Data,Visible=options.Visible);
names = ["WithinDataset","AcrossDataset"];
stems = [ ...
    "COMPASS_within_dataset_contextual_domain_agreement", ...
    "COMPASS_across_dataset_contextual_domain_agreement"];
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

fprintf('\nCOMPASS Results Subsection 3C figure suite complete\n');
fprintf('  Two contextual-domain figures: %s\n',figureDirectory);
fprintf('  Comparison-level source table: %s\n',dataDirectory);
end
