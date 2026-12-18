%% Validate curated figure assets
% This fast check does not require the study data or regenerated figures.

ManuscriptFigureDriverPath = which('ManuscriptFigureDriver');
if isempty(ManuscriptFigureDriverPath)
    ManuscriptFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
assert(isfile(ManuscriptFigureDriverPath), ...
    'Could not locate ManuscriptFigureDriver.m.');
ManuscriptFigureSuiteRoot = fileparts(ManuscriptFigureDriverPath);
addpath(ManuscriptFigureSuiteRoot);
setup_COMPASS();

COMPASS_FigureAssetAudit = validate_COMPASS_figure_assets();
disp(COMPASS_FigureAssetAudit(:, ...
    {'AssetFile','Role','Exists','BytesMatch','HashMatch'}));

%% Audit every LaTeX figure reference
% Set COMPASS_MANUSCRIPT_TEX to use another manuscript. The local CICADA
% checkout is detected automatically for the current development layout.

ManuscriptFigureDriverPath = which('ManuscriptFigureDriver');
if isempty(ManuscriptFigureDriverPath)
    ManuscriptFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
ManuscriptFigureSuiteRoot = fileparts(ManuscriptFigureDriverPath);
addpath(ManuscriptFigureSuiteRoot);
setup_COMPASS();

COMPASS_ManuscriptFile = string(getenv('COMPASS_MANUSCRIPT_TEX'));
if strlength(COMPASS_ManuscriptFile) == 0
    COMPASS_ManuscriptFile = fullfile( ...
        fileparts(fileparts(ManuscriptFigureSuiteRoot)), ...
        "CICADA","COMPASS_fMRI_manuscript_contextual_characterization.tex");
end
COMPASS_ManuscriptFigureAudit = validate_COMPASS_manuscript_figures( ...
    COMPASS_ManuscriptFile);
disp(COMPASS_ManuscriptFigureAudit(:, ...
    {'ManuscriptFile','GenerationClass','Generator','SourceExists'}));

%% Stage the reviewed final figures beside the manuscript
% Existing files with different content are protected. Change Overwrite to
% true only after reviewing the regenerated figure differences.

ManuscriptFigureDriverPath = which('ManuscriptFigureDriver');
if isempty(ManuscriptFigureDriverPath)
    ManuscriptFigureDriverPath = matlab.desktop.editor.getActiveFilename;
end
ManuscriptFigureSuiteRoot = fileparts(ManuscriptFigureDriverPath);
addpath(ManuscriptFigureSuiteRoot);
setup_COMPASS();

COMPASS_ManuscriptFile = string(getenv('COMPASS_MANUSCRIPT_TEX'));
if strlength(COMPASS_ManuscriptFile) == 0
    COMPASS_ManuscriptFile = fullfile( ...
        fileparts(fileparts(ManuscriptFigureSuiteRoot)), ...
        "CICADA","COMPASS_fMRI_manuscript_contextual_characterization.tex");
end
COMPASS_ManuscriptFigureStaging = stage_COMPASS_manuscript_figures( ...
    COMPASS_ManuscriptFile,Overwrite=false);
disp(COMPASS_ManuscriptFigureStaging);
