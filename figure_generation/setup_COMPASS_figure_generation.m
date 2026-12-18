function paths = setup_COMPASS_figure_generation(figureRoot)
%SETUP_COMPASS_FIGURE_GENERATION Add active figure code to the MATLAB path.
%   PATHS = SETUP_COMPASS_FIGURE_GENERATION() registers only the source
%   directories required to collect figure data, draw figures, run figure
%   suites, and manage manuscript assets. Generated output and curated
%   binary assets are deliberately excluded from the MATLAB path.

arguments
    figureRoot (1,1) string = ""
end

if strlength(figureRoot) == 0
    figureRoot = string(fileparts(mfilename('fullpath')));
end
assert(isfolder(figureRoot), ...
    'COMPASS:PaperFigures:MissingFigureRoot', ...
    'Figure-generation directory was not found: %s',figureRoot);

suiteRoot = string(fileparts(figureRoot));
sourceDirectories = [ ...
    figureRoot
    fullfile(figureRoot,"collectors")
    fullfile(figureRoot,"plots")
    fullfile(figureRoot,"suites")
    fullfile(figureRoot,"tools")
    ];

addpath(char(suiteRoot));
for directory = sourceDirectories'
    assert(isfolder(directory), ...
        'COMPASS:PaperFigures:MissingSourceDirectory', ...
        'Required figure source directory was not found: %s',directory);
    addpath(char(directory));
end

paths = struct();
paths.SuiteRoot = suiteRoot;
paths.FigureRoot = figureRoot;
paths.AssetRoot = fullfile(figureRoot,"assets");
paths.OutputRoot = fullfile(figureRoot,"output");
paths.Collectors = fullfile(figureRoot,"collectors");
paths.Plots = fullfile(figureRoot,"plots");
paths.Suites = fullfile(figureRoot,"suites");
paths.Tools = fullfile(figureRoot,"tools");
end
