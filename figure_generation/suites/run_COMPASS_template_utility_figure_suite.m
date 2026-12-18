function Outputs = run_COMPASS_template_utility_figure_suite(options)
%RUN_COMPASS_TEMPLATE_UTILITY_FIGURE_SUITE Export subsection 6 figures.

arguments
    options.OutputRoot (1,1) string = ""
    options.TemplateUtilityRoot (1,1) string = ""
    options.SubjectTimecourseDirectory (1,1) string = ""
    options.SubjectTimecoursePattern (1,1) string = ...
        "BSNIP2_MOOICAR_COMPASS_Selected_sub*_timecourses_ica_s1_.nii"
    options.ExpectedSubjects (1,1) double {mustBeInteger,mustBePositive} = 295
    options.LinearDetrend (1,1) logical = true
    options.SplitHalf (1,1) logical = false
    options.SplitSeed (1,1) double {mustBeInteger,mustBeNonnegative} = 1731
    options.SubjectGroups table = table()
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double = 300
    options.SaveFIG (1,1) logical = true
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(paths.OutputRoot,"results_subsection_6");
    if options.SplitHalf || ~isempty(options.SubjectGroups)
        options.OutputRoot = fullfile(options.OutputRoot,"fnc_subsets");
    end
end
figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(figureDirectory), mkdir(figureDirectory); end
if ~isfolder(dataDirectory), mkdir(dataDirectory); end

if strlength(options.TemplateUtilityRoot) == 0
    Data = collect_COMPASS_template_utility_figure_data();
    connectivityRoot = Data.TemplateUtilityRoot;
else
    Data = collect_COMPASS_template_utility_figure_data( ...
        TemplateUtilityRoot=options.TemplateUtilityRoot);
    connectivityRoot = options.TemplateUtilityRoot;
end

Connectivity = collect_COMPASS_selected_connectivity_heatmap_data( ...
    TemplateUtilityRoot=connectivityRoot, ...
    SubjectTimecourseDirectory=options.SubjectTimecourseDirectory, ...
    SubjectTimecoursePattern=options.SubjectTimecoursePattern, ...
    ExpectedSubjects=options.ExpectedSubjects, ...
    LinearDetrend=options.LinearDetrend, ...
    SplitHalf=options.SplitHalf,SplitSeed=options.SplitSeed, ...
    SubjectGroups=options.SubjectGroups);
Data.Connectivity = Connectivity;

writetable(Data.TemplateFidelity,fullfile(dataDirectory, ...
    "template_fidelity_per_template_medians.csv"));
writetable(Data.BlindMatches,fullfile(dataDirectory, ...
    "group_average_blind_Hungarian_matches.csv"));
writetable(Data.DistributionSummary,fullfile(dataDirectory, ...
    "template_utility_distribution_summary.csv"));
writetable(Data.Audit,fullfile(dataDirectory, ...
    "template_utility_source_value_audit.csv"));
writetable(Connectivity.Order,fullfile(dataDirectory, ...
    "COMPASS_Selected54_connectivity_display_order.csv"));
writematrix(Connectivity.GroupMeanFNCR, ...
    fullfile(dataDirectory, ...
    "COMPASS_Selected54_BSNIP2_group_mean_static_FNC_r.csv"));
writematrix(Connectivity.GroupMeanFNCZ, ...
    fullfile(dataDirectory, ...
    "COMPASS_Selected54_BSNIP2_group_mean_static_FNC_Fisher_z.csv"));
save(fullfile(dataDirectory, ...
    "COMPASS_template_utility_figure_data.mat"),'Data');

Figures = plot_COMPASS_template_utility_figures( ...
    Data,Visible=options.Visible);
Figures.RepresentativeMontage = ...
    plot_COMPASS_representative_template_montage( ...
    fullfile(paths.AssetRoot,"gift_exports","selected_templates"), ...
    Visible=options.Visible);
ConnectivityFigures = plot_COMPASS_selected_connectivity_heatmaps( ...
    Connectivity,Visible=options.Visible);
names = ["TemplateFidelity","BlindERBM","BlindInfoMax", ...
    "RepresentativeMontage"];
stems = [ ...
    "COMPASS_template_fidelity_per_template_medians", ...
    "COMPASS_group_average_blind_BSNIP2_ERBM_Hungarian_abs_r", ...
    "COMPASS_group_average_blind_BSNIP2_InfoMax_Hungarian_abs_r", ...
    "COMPASS_selected_representative_domain_templates"];
uses = [ ...
    "Per-template median subject-to-prior fidelity", ...
    "Group-average correspondence with blind BSNIP2 ERBM", ...
    "Group-average correspondence with blind BSNIP2 InfoMax", ...
    "Representative COMPASS-selected prior from each domain"];

if isfield(Connectivity,'Groups')
    for groupIndex = 1:numel(Connectivity.Groups)
        group = Connectivity.Groups(groupIndex);
        name = "SubjectFNCGroup"+groupIndex;
        stem = "COMPASS_Selected54_BSNIP2_group_"+groupIndex+"_static_FNC";
        Figures.(char(name)) = ConnectivityFigures.SubjectFNCGroups(groupIndex);
        names(end+1) = name;
        stems(end+1) = stem+"_heatmap";
        uses(end+1) = sprintf('Fisher-z-averaged static FNC for %s (n = %d)', ...
            group.Label,group.Subjects);
        writematrix(group.GroupMeanFNCR,fullfile(dataDirectory,stem+"_r.csv"));
        writematrix(group.GroupMeanFNCZ, ...
            fullfile(dataDirectory,stem+"_Fisher_z.csv"));
    end
else
    Figures.SubjectFNC = ConnectivityFigures.SubjectFNC;
    names(end+1) = "SubjectFNC";
    stems(end+1) = "COMPASS_Selected54_BSNIP2_group_mean_static_FNC_heatmap";
    uses(end+1) = sprintf('Fisher-z-averaged static FNC across %d BSNIP2 participants', ...
        Connectivity.Subjects);
end

FigureFiles = struct();
manifestRows = cell(numel(names)*3,4);
manifestIndex = 0;
for figureIndex = 1:numel(names)
    files = export_COMPASS_figure(Figures.(char(names(figureIndex))), ...
        figureDirectory,stems(figureIndex), ...
        PNGResolution=options.PNGResolution,SaveFIG=options.SaveFIG);
    FigureFiles.(char(names(figureIndex))) = files;
    for fileIndex = 1:numel(files)
        [~,~,extension] = fileparts(files(fileIndex));
        manifestIndex = manifestIndex + 1;
        manifestRows(manifestIndex,:) = {names(figureIndex), ...
            uses(figureIndex),upper(erase(string(extension),".")), ...
            string(files(fileIndex))};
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

fprintf('\nCOMPASS Results Subsection 6 figure suite complete\n');
fprintf('  Template-utility plots, montage, and connectivity: %s\n', ...
    figureDirectory);
fprintf('  Audited plotted values and summaries: %s\n',dataDirectory);
disp(Data.DistributionSummary(:,{'Metric','BankLabel','Templates','Median'}));
end
