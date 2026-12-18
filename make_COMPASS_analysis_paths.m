function P = make_COMPASS_analysis_paths(outputRoot)
%MAKE_COMPASS_ANALYSIS_PATHS Construct the manuscript-analysis output tree.
%   P = MAKE_COMPASS_ANALYSIS_PATHS() uses COMPASS_OUTPUT_ROOT when set and
%   otherwise places outputs beside the configured data root. An explicit
%   output root may be supplied as the first input.

if nargin < 1 || strlength(string(outputRoot)) == 0
    environment = make_COMPASS_environment();
    outputRoot = environment.OutputRoot;
end

P = struct();
P.Root = string(outputRoot);
P.Characterization = fullfile(P.Root,"Characterization");
P.Reproducibility = fullfile(P.Root,"Reproducibility");
P.SpatialReproducibility = fullfile(P.Reproducibility,"SpatialComponents");
P.DomainCoverage = fullfile(P.Reproducibility,"FunctionalDomainCoverage");
P.NeuromarkCoverage = fullfile(P.Reproducibility,"NeuromarkCoverage");
P.MatchedAgreement = fullfile(P.Reproducibility,"MatchedAgreement");
P.Ablation = fullfile(P.Root,"Ablation");
P.AblationFigures = fullfile(P.Ablation,"Figures");
P.Perturbation = fullfile(P.Root,"Perturbation");
P.TemplateUtility = fullfile(P.Root,"TemplateUtility");
P.TemplateBanks = fullfile(P.TemplateUtility,"TemplateBanks");
P.TemplateBlindComparison = fullfile(P.TemplateUtility,"BlindComparison");
P.TemplateMOOICARBatches = fullfile(P.TemplateUtility,"MOOICARBatches");
P.TemplateMOOICARResults = fullfile(P.TemplateUtility,"MOOICARResults");
P.TemplateMOOICAREvaluation = fullfile(P.TemplateUtility,"MOOICAREvaluation");
end
