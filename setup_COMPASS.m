function environment = setup_COMPASS(overrides)
%SETUP_COMPASS Add COMPASS and its configured GIFT installation to MATLAB.
%   ENVIRONMENT = SETUP_COMPASS() resolves the local installation and adds
%   only active COMPASS code directories to the MATLAB path. Archived and
%   legacy analyses are intentionally excluded.

if nargin < 1
    overrides = struct();
end
environment = make_COMPASS_environment(overrides);

addpath(char(environment.SuiteRoot));
activeSubdirectories = ["src","paper_replication","mask_preparation"];
for directory = activeSubdirectories
    pathName = fullfile(environment.SuiteRoot, directory);
    if isfolder(pathName)
        addpath(char(pathName));
    end
end

figureRoot = fullfile(environment.SuiteRoot,"figure_generation");
if isfolder(figureRoot)
    addpath(char(figureRoot));
    setup_COMPASS_figure_generation(figureRoot);
end

giftCodeRoot = fullfile(environment.GiftRoot, "gift", "GroupICAT");
if isfolder(giftCodeRoot) && exist('icatb_read_data', 'file') ~= 2
    addpath(genpath(char(giftCodeRoot)));
end
end
