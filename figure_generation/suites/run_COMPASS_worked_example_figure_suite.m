function Outputs = run_COMPASS_worked_example_figure_suite(options)
%RUN_COMPASS_WORKED_EXAMPLE_FIGURE_SUITE Export two GSP ERBM panels for LaTeX.
%   Uses the saved temporal-scoring inputs and profile tables, the audited
%   template-selection table, and the original GIFT display assets.

arguments
    options.OutputRoot (1,1) string = ""
    options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double {mustBePositive} = 300
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
paths = setup_COMPASS_figure_generation(figureRoot);
environment = setup_COMPASS();
catalog = make_COMPASS_dataset_catalog();
cfg = catalog([catalog.Dataset] == "GSP" & [catalog.Algorithm] == "ERBM");
resultFile = fullfile(cfg.out_dir,cfg.ResultsPrefix + "_COMPASS_results.mat");
selectionFile = fullfile(environment.OutputRoot,"TemplateUtility", ...
    "component_selection_current_COMPASS.csv");
if options.OutputRoot == ""
    options.OutputRoot = fullfile(paths.OutputRoot,"methods_worked_example");
end

warningState = warning('off','MATLAB:unknownElementsNowStruc');
restoreWarning = onCleanup(@() warning(warningState));
loaded = load(resultFile,'R');
clear restoreWarning
R = loaded.R;
reference = make_COMPASS_reference_config();
assert(string(R.COMPASSConfigSchemaVersion) == string(reference.SchemaVersion), ...
    'The worked example requires the current COMPASS result.');

selection = readtable(selectionFile,TextType="string");
ids = [42;87];
[found,rows] = ismember(ids,selection.IC);
assert(all(found),'The template-selection table must contain IC42 and IC87.');
selection = selection(rows,:);
priority = select_components(R.ComponentPriorityTable,ids);
tissue = select_components(R.T_tissue,ids);
spatial = select_components(R.T_spatial,ids);
temporal = select_components(R.T_temporal,ids);
severeTier = R.ComponentPriority.Config.severe_tier_min;
hardFlagCount = double(tissue.TissueTier >= severeTier) + ...
    double(spatial.SpatialTier >= severeTier) + double(selection.HardAnatomyFlag);
assert(isequal(string(priority.PriorityClass),selection.PriorityClass) && ...
    isequal(tissue.TissueTier,selection.TissueTier) && ...
    isequal(spatial.SpatialTier,selection.SpatialTier) && ...
    isequal(temporal.TemporalTier,selection.TemporalTier) && ...
    isequal(priority.HardFlagCount,hardFlagCount), ...
    'The saved COMPASS profile and selection results disagree.');
% These are fixed manuscript examples and their original GIFT assets.
% A new choice of examples requires a fresh check of the figure wording.
assert(isequal(tissue.TissueTier,[1;4]) && ...
    isequal(spatial.SpatialTier,[1;4]) && all(temporal.TemporalTier == 1) && ...
    all(temporal.ConcernCount == 0) && ~any(selection.HardAnatomyFlag) && ...
    isequal(extractBefore(selection.PriorityClass,":"),["A";"E"]) && ...
    isequal(selection.PassedDomains,["Visual";"Cognitive Control"]) && ...
    isequal(logical(selection.DomainKeepAny),[true;false]), ...
    'The saved findings changed. Review the worked-example annotations.');

raw = double(R.TemporalEval.TimeCourses(:,ids));
assert(all(isfinite(raw),'all') && all(std(raw,0,1) > 0), ...
    'The worked example requires finite and nonconstant time courses.');
standardized = (raw - mean(raw,1)) ./ std(raw,0,1);
timeSeconds = (0:size(raw,1)-1)' * R.TemporalTRUsed;
assert(all(isfinite(timeSeconds)) && R.TemporalTRUsed > 0, ...
    'A valid repetition time is required to plot elapsed time.');

Profiles = selection(:,["IC","PriorityClass","TissueTier","SpatialTier", ...
    "TemporalTier","HardAnatomyFlag","PassedDomains","DomainKeepAny", ...
    "IncludedDomains","Strength_VI","Strength_CC"]);
Profiles.ArtifactEnergyShare = tissue.ArtifactEnergyFrac;
Profiles.ArtifactActivationShare = tissue.ArtifactActivationFrac;
Profiles.TopTwoClusterMassFraction = spatial.Top2MassFrac;
Profiles.EffectiveClusterCount = spatial.EffectiveClusterCount;
Profiles.TemporalConcernCount = temporal.ConcernCount;
Profiles.OverlapStrength = [selection.Strength_VI(1);selection.Strength_CC(2)];
TimeCourses = table(timeSeconds,raw(:,1),raw(:,2), ...
    standardized(:,1),standardized(:,2), ...
    'VariableNames',["TimeSeconds","IC42Mean","IC87Mean","IC42Z","IC87Z"]);

assetDirectory = fullfile(paths.AssetRoot,"gift_exports","priority_class_examples");
mapFiles = fullfile(assetDirectory,"GSP_ERBM_SC" + ids + ".png");
figures = plot_COMPASS_worked_example(timeSeconds,standardized,mapFiles, ...
    Visible=options.Visible);
files = strings(2,numel(figures));
for k = 1:numel(figures)
    files(:,k) = export_COMPASS_figure(figures(k),fullfile(options.OutputRoot,"figures"), ...
        "COMPASS_worked_example_IC" + ids(k),PNGResolution=options.PNGResolution);
end
dataDirectory = fullfile(options.OutputRoot,"data");
if ~isfolder(dataDirectory), mkdir(dataDirectory); end
writetable(Profiles,fullfile(dataDirectory,"COMPASS_worked_example_profiles.csv"));
writetable(TimeCourses,fullfile(dataDirectory,"COMPASS_worked_example_time_courses.csv"));
Sources = table(["COMPASS results";"Expanded-set selection";"IC42 map";"IC87 map"], ...
    [string(resultFile);selectionFile;mapFiles], ...
    'VariableNames',["Source","File"]);
writetable(Sources,fullfile(dataDirectory,"COMPASS_worked_example_sources.csv"));
Outputs = struct('FigureFiles',files(:),'Profiles',Profiles, ...
    'TimeCourses',TimeCourses,'Sources',Sources);
if options.Visible == "off", close(figures); end
end

function rows = select_components(source,ids)
[found,indices] = ismember(ids,source.IC);
assert(all(found),'A COMPASS result table is missing an example component.');
rows = source(indices,:);
end
