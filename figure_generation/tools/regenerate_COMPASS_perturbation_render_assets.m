function Report = regenerate_COMPASS_perturbation_render_assets(options)
%REGENERATE_COMPASS_PERTURBATION_RENDER_ASSETS Rebuild GIFT render panels.
%   This helper intentionally regenerates the spatial and tissue panels
%   used in the perturbation figures from their saved NIfTI states. The
%   threshold is a display setting only; it does not alter the COMPASS
%   measurements, tiers, priority classes, or selected perturbation doses.

arguments
    options.DisplayThreshold (1,1) double {mustBePositive} = 1.64
    options.PerturbationRoot (1,1) string = ""
    options.AssetRoot (1,1) string = ""
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

environment = make_COMPASS_environment();
if strlength(options.PerturbationRoot) == 0
    options.PerturbationRoot = fullfile(environment.OutputRoot, ...
        "Perturbation","GSP_ERBM");
end
if strlength(options.AssetRoot) == 0
    figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
    options.AssetRoot = fullfile(figureRoot,"assets","gift_exports");
end

giftRoot = fullfile(environment.GiftRoot,"gift","GroupICAT");
if isempty(which('icatb_display_composite'))
    addpath(genpath(char(giftRoot)));
end
assert(~isempty(which('icatb_display_composite')), ...
    'COMPASS:MissingGIFTDisplay', ...
    'GIFT display functions were not found beneath %s.',giftRoot);

spatialDirectory = fullfile(options.PerturbationRoot,"IC_021", ...
    "replicate_01","spatialgaussianredistribution");
tissueDirectory = fullfile(options.PerturbationRoot,"IC_031", ...
    "replicate_01","tissuebroadredistribution");

panelType = [repmat("Spatial",4,1);repmat("Tissue",4,1)];
tier = [1;2;3;4;1;2;3;4];
dose = [0;0.10;0.60;1.00;0;0.20;0.40;0.90];
sourceFile = [ ...
    fullfile(spatialDirectory,"GSP_ERBM_IC021_rep01_spatialgaussianredistribution_volume_01_dose_0p0000_spatialTier_1_priority_A.nii"); ...
    fullfile(spatialDirectory,"GSP_ERBM_IC021_rep01_spatialgaussianredistribution_volume_04_dose_0p1000_spatialTier_2_priority_A.nii"); ...
    fullfile(spatialDirectory,"GSP_ERBM_IC021_rep01_spatialgaussianredistribution_volume_07_dose_0p6000_spatialTier_3_priority_B.nii"); ...
    fullfile(spatialDirectory,"GSP_ERBM_IC021_rep01_spatialgaussianredistribution_volume_09_dose_1p0000_spatialTier_4_priority_E.nii"); ...
    fullfile(tissueDirectory,"GSP_ERBM_IC031_rep01_tissuebroadredistribution_volume_01_dose_0p0000_tissueTier_1_priority_A.nii"); ...
    fullfile(tissueDirectory,"GSP_ERBM_IC031_rep01_tissuebroadredistribution_volume_04_dose_0p2000_tissueTier_2_priority_A.nii"); ...
    fullfile(tissueDirectory,"GSP_ERBM_IC031_rep01_tissuebroadredistribution_volume_06_dose_0p4000_tissueTier_3_priority_B.nii"); ...
    fullfile(tissueDirectory,"GSP_ERBM_IC031_rep01_tissuebroadredistribution_volume_10_dose_0p9000_tissueTier_4_priority_E.nii")];
outputFile = strings(8,1);
maximumDisplayedZ = nan(8,1);

for row = 1:numel(sourceFile)
    assert(isfile(sourceFile(row)), ...
        'COMPASS:MissingPerturbationRenderSource', ...
        'Required perturbation state was not found: %s',sourceFile(row));

    if panelType(row) == "Spatial"
        outputDirectory = fullfile(options.AssetRoot, ...
            "perturbation_spatial");
        outputName = sprintf('IC21_Spatial_T%d.png',tier(row));
    else
        outputDirectory = fullfile(options.AssetRoot, ...
            "perturbation_tissue");
        outputName = sprintf('IC31_Tissue_T%d.png',tier(row));
    end
    if ~isfolder(outputDirectory), mkdir(outputDirectory); end
    outputFile(row) = fullfile(outputDirectory,outputName);

    render = icatb_display_composite(char(sourceFile(row)), ...
        'convert_to_zscores','yes', ...
        'image_values','absolute value', ...
        'threshold',options.DisplayThreshold, ...
        'display_type','render','title','');
    maximumDisplayedZ(row) = str2double(render.minMaxLabels{1,2});
    export_render_panel(render,outputFile(row), ...
        options.DisplayThreshold,options.Visible);
end

Report = table(panelType,tier,dose,sourceFile,outputFile, ...
    repmat(options.DisplayThreshold,8,1),maximumDisplayedZ, ...
    'VariableNames',{'PanelType','Tier','Dose','SourceFile','OutputFile', ...
    'DisplayThreshold','MaximumDisplayedZ'});
end

function export_render_panel(render,outputFile,threshold,visible)
% Lay out GIFT's six surface renders on a compact manuscript canvas.
figureWidth = 3.07;
fig = figure('Visible',char(visible),'Color','black', ...
    'InvertHardcopy','off','MenuBar','none','ToolBar','none');
fig.Units = 'inches';
fig.Position = [1 1 figureWidth figureWidth];
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 figureWidth figureWidth];
fig.PaperSize = [figureWidth figureWidth];

imageAxes = axes(fig,'Units','normalized', ...
    'Position',[0.075 0.015 0.735 0.970]);
image(imageAxes,render.slices);
axis(imageAxes,'image');
axis(imageAxes,'off');

overlayColorMap = render.cmap(1:64,:);
colorStrip = reshape(overlayColorMap(end:-1:1,:),[64 1 3]);
colorAxes = axes(fig,'Units','normalized', ...
    'Position',[0.845 0.430 0.034 0.145]);
image(colorAxes,colorStrip);
colorAxes.XTick = [];
colorAxes.YTick = [];
colorAxes.Box = 'on';
colorAxes.XColor = 'white';
colorAxes.YColor = 'white';
colorAxes.LineWidth = 0.75;

annotation(fig,'textbox',[0.770 0.585 0.180 0.045], ...
    'String',sprintf('%.1f',str2double(render.minMaxLabels{1,2})), ...
    'Color','white','EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName','Arial','FontSize',12);
annotation(fig,'textbox',[0.770 0.375 0.180 0.045], ...
    'String',sprintf('%.2f',threshold), ...
    'Color','white','EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName','Arial','FontSize',12);

print(fig,char(outputFile),'-dpng','-r300');
close(fig);
end
