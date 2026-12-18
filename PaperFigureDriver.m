%% Results Subsection 1: COMPASS characterization across six decompositions
% Generates the first Results figure set:
%   1. priority-class distribution with curated GIFT examples;
%   2. tissue, spatial, and temporal tier distributions;
%   3. dominant anatomical-region distributions.
%
% This section reads the six saved canonical COMPASS results. It does not
% rerun ICA, COMPASS characterization, reproducibility, ablation, or
% perturbation analyses.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    % Supports running this section from an open Editor tab before the
    % SCEvalSuite directory has been added to the MATLAB path.
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);

PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
assert(isfolder(PaperFigureCodeDirectory), ...
    'COMPASS:PaperFigures:MissingCodeDirectory', ...
    'Figure-generation directory was not found: %s', ...
    PaperFigureCodeDirectory);
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS();
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection1OutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_1');

% Reuse an already loaded six-run COMPASS structure when available.
% Otherwise, run_COMPASS_figure_suite loads the saved canonical results.
if exist('COMPASS','var') && isstruct(COMPASS) && ...
        numel(fieldnames(COMPASS)) == 6
    Subsection1SourceCOMPASS = COMPASS;
else
    Subsection1SourceCOMPASS = struct();
end

COMPASS_ResultsSubsection1Figures = run_COMPASS_figure_suite( ...
    Subsection1SourceCOMPASS, ...
    OutputRoot=Subsection1OutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

COMPASS_ResultsSubsection1Composite = ...
    run_COMPASS_priority_class_composite_suite( ...
    OutputRoot=Subsection1OutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection1Figures.Manifest);
disp(COMPASS_ResultsSubsection1Composite.Manifest);
fprintf('\nResults Subsection 1 figures:\n%s\n', ...
    fullfile(Subsection1OutputRoot,'figures'));

%% Results Subsection 2: Allen-style functional-domain assignments
% Generates three independent figures, one for each dataset. Each figure
% compares ERBM with InfoMax and shows expanded-set domain memberships split
% by COMPASS priority class. The redundant six-run count table is saved as
% source data but is not rendered as a manuscript figure.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection2OutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_2');
if exist('COMPASS','var') && isstruct(COMPASS) && ...
        numel(fieldnames(COMPASS)) == 6
    Subsection2SourceCOMPASS = COMPASS;
else
    Subsection2SourceCOMPASS = struct();
end

COMPASS_ResultsSubsection2Figures = ...
    run_COMPASS_domain_assignment_figure_suite( ...
    Subsection2SourceCOMPASS, ...
    OutputRoot=Subsection2OutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection2Figures.Manifest);
fprintf('\nResults Subsection 2 figures:\n%s\n', ...
    fullfile(Subsection2OutputRoot,'figures'));

%% Results Subsection 3A: Hungarian-matched spatial correlations
% Generates two boxplot figures from the saved reproducibility suite:
%   1. within-dataset ERBM versus InfoMax assignments;
%   2. across-dataset assignments within ERBM and InfoMax.
% Every boxplot displays all 100 one-to-one Hungarian assignments from the
% all-component analysis in the six-run common mask. Labels report the
% number accepted at |r| >= 0.40. This section does not rerun matching.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection3AOutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_3a');
COMPASS_ResultsSubsection3AFigures = ...
    run_COMPASS_matched_correlation_figure_suite( ...
    OutputRoot=Subsection3AOutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection3AFigures.Manifest);
fprintf('\nResults Subsection 3A figures:\n%s\n', ...
    fullfile(Subsection3AOutputRoot,'figures'));

%% Results Subsection 3B: Exact characterization agreement
% Generates three agreement figures:
%   1. the three within-dataset ERBM-versus-InfoMax comparisons;
%   2. all six across-dataset comparisons, separated into ERBM and InfoMax;
%   3. pooled between-dataset agreement by spatial-correlation cutoff.
% The first two figures use accepted pairs. The pooled figure uses all
% saved between-dataset assignments, grouped by the same cutoff.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection3BOutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_3b');
COMPASS_ResultsSubsection3BFigures = ...
    run_COMPASS_exact_agreement_figure_suite( ...
    OutputRoot=Subsection3BOutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection3BFigures.Data.PerComparison);
disp(COMPASS_ResultsSubsection3BFigures.Manifest);
fprintf('\nResults Subsection 3B figures:\n%s\n', ...
    fullfile(Subsection3BOutputRoot,'figures'));

%% Results Subsection 3C: Contextual functional-domain agreement
% Generates two unpooled contextual-domain figures:
%   1. the three within-dataset ERBM-versus-InfoMax comparisons;
%   2. all six across-dataset comparisons, separated into ERBM and InfoMax.
% Squares show the fraction of accepted spatial pairs with an expanded
% domain assignment on both sides. Circles show the fraction of those
% jointly assigned pairs sharing at least one domain. The denominators are
% kept separate and printed beside every point.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection3COutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_3c');
COMPASS_ResultsSubsection3CFigures = ...
    run_COMPASS_domain_overlap_figure_suite( ...
    OutputRoot=Subsection3COutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection3CFigures.Data.Comparisons);
disp(COMPASS_ResultsSubsection3CFigures.Manifest);
fprintf('\nResults Subsection 3C figures:\n%s\n', ...
    fullfile(Subsection3COutputRoot,'figures'));

%% Results Subsection 3D: Merged functional-domain spatial coverage
% Generates two annotated Dice heatmaps:
%   1. internal COMPASS reproducibility for the nine primary comparisons;
%   2. external correspondence of each COMPASS run with NeuroMark.
% It also generates the paired main-text spatial overlay and the GSP ERBM
% versus NeuroMark appendix overlay directly from saved union-support maps.
% Every domain-specific Dice value is shown, followed by a median row.
% The collector requires the saved six-run and NeuroMark-compatible masks
% to be exactly equal before the two panels may be interpreted together.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection3DOutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_3d');
COMPASS_ResultsSubsection3DFigures = ...
    run_COMPASS_domain_dice_figure_suite( ...
    OutputRoot=Subsection3DOutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

COMPASS_ResultsSubsection3DOverlays = ...
    run_COMPASS_merged_domain_overlay_figure_suite( ...
    OutputRoot=Subsection3DOutputRoot, ...
    Visible="on", ...
    PNGResolution=300);

disp(COMPASS_ResultsSubsection3DFigures.Data.ColumnSummary);
disp(COMPASS_ResultsSubsection3DFigures.Data.MaskAudit);
disp(COMPASS_ResultsSubsection3DFigures.Manifest);
disp(COMPASS_ResultsSubsection3DOverlays.Manifest);
fprintf('\nResults Subsection 3D figures:\n%s\n', ...
    fullfile(Subsection3DOutputRoot,'figures'));

%% Results Subsection 4: Prespecified threshold sensitivity
% Generates the complete 14-by-6 priority-class sensitivity matrix from the
% saved canonical ablation summary. Each cell reports the number of the 100
% components whose priority class changed and the most common transition.
% This section does not rerun the sensitivity analysis or reclassify any
% component.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection4OutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_4');
COMPASS_ResultsSubsection4Figure = ...
    run_COMPASS_ablation_sensitivity_figure_suite( ...
    OutputRoot=Subsection4OutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection4Figure.Data.CellTable);
disp(COMPASS_ResultsSubsection4Figure.Manifest);
fprintf('\nResults Subsection 4 figure:\n%s\n', ...
    fullfile(Subsection4OutputRoot,'figures'));

%% Results Subsection 5: Temporal additive-outlier example
% Generates four independent IC13 time-course panels representing Temporal
% Tiers 1--4 at 0, 3.5, 4, and 8 baseline-SD outlier amplitudes. It also
% exports a 2-by-2 composite. All panels use the same axes, and orange points
% identify the fixed time points perturbed at every nonzero dose. The saved
% temporal perturbation CSV is read directly; no perturbation is rerun. Exact
% GIFT exports for the spatial and tissue examples are staged from the
% curated asset directory into the same output folder.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

Subsection5OutputRoot = fullfile( ...
    PaperFigureCodeDirectory,'output','results_subsection_5');
COMPASS_ResultsSubsection5TemporalFigures = ...
    run_COMPASS_temporal_perturbation_figure_suite( ...
    OutputRoot=Subsection5OutputRoot, ...
    Visible="on", ...
    PNGResolution=300, ...
    SaveFIG=true);

disp(COMPASS_ResultsSubsection5TemporalFigures.Data.SelectionTable);
disp(COMPASS_ResultsSubsection5TemporalFigures.Manifest);
fprintf('\nResults Subsection 5 temporal figures:\n%s\n', ...
    fullfile(Subsection5OutputRoot,'figures'));

%% Results Subsection 6: Constrained-ICA template utility
% Generates three independent template-level distribution figures:
%   1. subject-to-prior fidelity summarized within each template;
%   2. group-average correspondence with blind BSNIP2 ERBM components;
%   3. group-average correspondence with blind BSNIP2 InfoMax components.
% It also creates the representative-domain montage and the reported
% group-mean static-FNC heatmap from all 295 BSNIP2 participants.
% Fidelity is never plotted as 295-by-template pooled observations. Each
% plotted point is one template's median across the 295 subjects. Blind
% points are the saved one-to-one Hungarian assignments of the sign-aligned
% group-average constrained maps. The collector audits every saved count and
% bank-level median before generating a figure. The representative montage
% reads its seven exact GIFT panels from the curated asset directory.

PaperFigureDriverPath = which('PaperFigureDriver');
if isempty(PaperFigureDriverPath)
    PaperFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(PaperFigureDriverPath) && isfile(PaperFigureDriverPath), ...
    'COMPASS:PaperFigures:DriverLocation', ...
    ['Could not locate PaperFigureDriver.m. Open the saved file from the ' ...
     'SCEvalSuite directory and run this section again.']);
PaperFigureDriverDirectory = fileparts(PaperFigureDriverPath);
PaperFigureCodeDirectory = fullfile( ...
    PaperFigureDriverDirectory,'figure_generation');
addpath(PaperFigureDriverDirectory);
addpath(PaperFigureCodeDirectory);
setup_COMPASS_figure_generation(PaperFigureCodeDirectory);

COMPASS_ResultsSubsection6Figures = ...
    run_COMPASS_template_utility_figure_suite(Visible="on");
COMPASS_SplitHalfFNCFigures = ...
    run_COMPASS_template_utility_figure_suite(SplitHalf=true,Visible="on");
Subsection6OutputRoot = COMPASS_ResultsSubsection6Figures.OutputRoot;

disp(COMPASS_ResultsSubsection6Figures.Data.Audit);
disp(COMPASS_ResultsSubsection6Figures.Manifest);
fprintf('\nResults Subsection 6 figures:\n%s\n', ...
    fullfile(Subsection6OutputRoot,'figures'));

%% Methods: COMPASS worked example
% Reads the saved GSP ERBM profiles and exports the two LaTeX panels.
setup_COMPASS();
COMPASS_WorkedExampleFigures = run_COMPASS_worked_example_figure_suite(Visible="on");
