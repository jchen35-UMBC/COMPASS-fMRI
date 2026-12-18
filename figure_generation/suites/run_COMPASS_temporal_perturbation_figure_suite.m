function Outputs = run_COMPASS_temporal_perturbation_figure_suite(options)
%RUN_COMPASS_TEMPORAL_PERTURBATION_FIGURE_SUITE Export subsection 5 traces.

arguments
    options.OutputRoot (1,1) string = ""
    options.DataDirectory (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_5");
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end
copy_COMPASS_curated_figure_assets( ...
    "gift_exports/perturbation_spatial",figureDirectory,"IC21_Spatial_T*.png");
copy_COMPASS_curated_figure_assets( ...
    "gift_exports/perturbation_tissue",figureDirectory,"IC31_Tissue_T*.png");

if strlength(options.DataDirectory) == 0
    Data = collect_COMPASS_temporal_perturbation_figure_data();
else
    Data = collect_COMPASS_temporal_perturbation_figure_data( ...
        DataDirectory=options.DataDirectory);
end
writetable(Data.SelectionTable,fullfile(dataDirectory, ...
    "IC13_temporal_selected_states.csv"));
writetable(Data.SelectedTimecourseTable,fullfile(dataDirectory, ...
    "IC13_temporal_selected_timecourses_baseline_SD.csv"));
save(fullfile(dataDirectory, ...
    "COMPASS_temporal_perturbation_figure_data.mat"),'Data');

Figures = plot_COMPASS_temporal_perturbation_figures( ...
    Data,Visible=options.Visible);
baseNames = strings(1,numel(Figures));
for q = 1:numel(Data.TemporalTiers)
    baseNames(q) = sprintf('IC13_Temporal_T%d',Data.TemporalTiers(q));
end
baseNames(end) = "IC13_Temporal_TierSequence";

allFiles = strings(0,1);
manifestRows = cell(0,5);
for q = 1:numel(Figures)
    files = export_temporal_figure(Figures(q),figureDirectory, ...
        baseNames(q),options.PNGResolution,options.SaveFIG);
    allFiles = [allFiles;files(:)]; %#ok<AGROW>
    if q <= numel(Data.TemporalTiers)
        use = sprintf('Dose %g SD; Temporal Tier %d; Priority %s', ...
            Data.TargetDoses(q),Data.TemporalTiers(q), ...
            Data.PriorityClasses(q));
    else
        use = 'Four-state temporal perturbation 2-by-2 layout';
    end
    for f = 1:numel(files)
        [~,~,extension] = fileparts(files(f));
        manifestRows(end+1,:) = {char(baseNames(q)),use, ...
            upper(erase(string(extension),".")),char(files(f)), ...
            char(Data.TimecourseFile)}; %#ok<AGROW>
    end
end
Manifest = cell2table(manifestRows,'VariableNames', ...
    {'Figure','State','Format','File','SourceTimecourseFile'});
writetable(Manifest,fullfile(dataDirectory,"figure_export_manifest.csv"));

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.Data = Data;
Outputs.Figures = Figures;
Outputs.FigureFiles = allFiles;
Outputs.Manifest = Manifest;

fprintf('\nCOMPASS Results Subsection 5 temporal figures complete\n');
fprintf('  Four individual panels and one 2-by-2 composite: %s\n', ...
    figureDirectory);
fprintf('  Exact plotted values and source audit: %s\n',dataDirectory);
end

function files = export_temporal_figure(fig,outputDirectory,baseName, ...
        resolution,saveEditableFigure)
% MATLAB's Windows PNG backend can occasionally fail to open an otherwise
% writable nested destination path. First use the common exporter. If and
% only if that specific file-opening failure occurs, render to the system
% temporary directory and move the completed exports into place.
try
    files = export_COMPASS_figure(fig,outputDirectory,baseName, ...
        PNGResolution=resolution,SaveFIG=saveEditableFigure);
    return
catch exception
    isFileOpenFailure = contains(exception.message,"PNG library failed", ...
        'IgnoreCase',true) || contains(exception.message, ...
        "Could not open file",'IgnoreCase',true);
    if ~isFileOpenFailure
        rethrow(exception)
    end
    warning('COMPASS:PaperFigures:PNGTemporaryFallback', ...
        ['The MATLAB PNG backend could not open the final path directly. ' ...
         'Rendering through a temporary file instead. Original error: %s'], ...
        exception.message);
end

assert(isfolder(outputDirectory), ...
    'COMPASS:PaperFigures:MissingFigureDirectory', ...
    'Figure directory does not exist: %s',outputDirectory);
probeFile = fullfile(outputDirectory,"COMPASS_write_probe.tmp");
[probeID,probeMessage] = fopen(probeFile,'w');
assert(probeID >= 0,'COMPASS:PaperFigures:FigureDirectoryNotWritable', ...
    'Figure directory is not writable: %s\n%s', ...
    outputDirectory,probeMessage);
fclose(probeID);
delete(probeFile);

pngFile = fullfile(outputDirectory,baseName+".png");
pdfFile = fullfile(outputDirectory,baseName+".pdf");
temporaryPNG = string(tempname)+".png";
temporaryPDF = string(tempname)+".pdf";
temporaryCleanup = onCleanup(@()delete_if_present( ...
    [temporaryPNG temporaryPDF]));

print(fig,char(temporaryPNG),'-dpng',sprintf('-r%d',resolution));
exportgraphics(fig,temporaryPDF,'ContentType','vector', ...
    'BackgroundColor','white');
[pngMoved,pngMessage] = movefile(temporaryPNG,pngFile,'f');
assert(pngMoved,'COMPASS:PaperFigures:MovePNGFailed', ...
    'Could not move the rendered PNG to %s.\n%s',pngFile,pngMessage);
[pdfMoved,pdfMessage] = movefile(temporaryPDF,pdfFile,'f');
assert(pdfMoved,'COMPASS:PaperFigures:MovePDFFailed', ...
    'Could not move the rendered PDF to %s.\n%s',pdfFile,pdfMessage);

files = [pngFile;pdfFile];
if saveEditableFigure
    figFile = fullfile(outputDirectory,baseName+".fig");
    savefig(fig,figFile);
    files(end+1,1) = figFile;
end
clear temporaryCleanup
end

function delete_if_present(files)
for file = files
    if isfile(file), delete(file); end
end
end
