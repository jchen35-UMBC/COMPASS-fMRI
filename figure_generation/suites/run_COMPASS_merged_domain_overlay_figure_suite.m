function Outputs = run_COMPASS_merged_domain_overlay_figure_suite(options)
%RUN_COMPASS_MERGED_DOMAIN_OVERLAY_FIGURE_SUITE Export domain-map overlays.
%   Saved union-merged domain support maps are rendered at common world
%   coordinates with GIFT. No component selection, domain assignment, or
%   support threshold is recomputed by this figure suite.

arguments
    options.OutputRoot (1,1) string = ""
    options.CoverageFile (1,1) string = ""
    options.SourceDataFile (1,1) string = ""
    options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "off"
    options.PNGResolution (1,1) double {mustBePositive} = 300
end

figureRoot = string(fileparts(fileparts(mfilename('fullpath'))));
addpath(char(figureRoot));
figurePaths = setup_COMPASS_figure_generation(figureRoot);
if strlength(options.OutputRoot) == 0
    options.OutputRoot = fullfile(figurePaths.OutputRoot, ...
        "results_subsection_3d");
end

environment = make_COMPASS_environment();
giftRoot = fullfile(environment.GiftRoot,"gift","GroupICAT");
if isempty(which('icatb_display_composite'))
    addpath(genpath(char(giftRoot)));
end
assert(~isempty(which('icatb_display_composite')), ...
    'COMPASS:PaperFigures:MissingGIFTDisplay', ...
    'GIFT display functions were not found beneath %s.',giftRoot);

figureDirectory = fullfile(options.OutputRoot,"figures");
dataDirectory = fullfile(options.OutputRoot,"data");
mapDirectory = fullfile(options.OutputRoot,"maps");
auditDirectory = fullfile(options.OutputRoot,"audit","domain_cards");
directories = [figureDirectory dataDirectory mapDirectory auditDirectory];
for directory = directories
    if ~isfolder(directory), mkdir(directory); end
end

[domains,abbreviations,erbmUnion,infomaxUnion,neuromarkUnion,V, ...
    coordinates,sourceDescription] = load_overlay_inputs(options,environment);

% The paired main-text panels share identity colors and yellow overlap.
% The standalone appendix panel uses the palette stated in its caption.
identityColors = struct( ...
    'ERBM',hex_to_rgb("#FF2D2D"), ...
    'InfoMax',hex_to_rgb("#006CFF"), ...
    'NeuroMark',hex_to_rgb("#00C853"), ...
    'Overlap',hex_to_rgb("#FFD600"), ...
    'Text',[0.05 0.16 0.23]);
erbmInfomaxColors = pair_colors( ...
    identityColors.ERBM,identityColors.InfoMax,identityColors);
infomaxNeuromarkColors = pair_colors( ...
    identityColors.InfoMax,identityColors.NeuroMark,identityColors);
erbmNeuromarkColors = pair_colors( ...
    identityColors.NeuroMark,identityColors.InfoMax,identityColors);
erbmNeuromarkColors.Overlap = hex_to_rgb("#9467BD");

[erbmInfomaxFile,erbmInfomaxStats,erbmInfomaxImages] = ...
    make_pair_overlay(erbmUnion,infomaxUnion,domains,abbreviations, ...
    coordinates,V,erbmInfomaxColors,figureDirectory,mapDirectory,auditDirectory, ...
    "COMPASS_GSP_ERBM_GSP_Infomax_merged_domain_overlap", ...
    "GSP ERBM","GSP Infomax", ...
    "Merged Functional-Domain Coverage: GSP ERBM and GSP Infomax", ...
    options);

[infomaxNeuromarkFile,infomaxNeuromarkStats,infomaxNeuromarkImages] = ...
    make_pair_overlay(infomaxUnion,neuromarkUnion,domains,abbreviations, ...
    coordinates,V,infomaxNeuromarkColors,figureDirectory,mapDirectory,auditDirectory, ...
    "COMPASS_GSP_Infomax_Neuromark_merged_domain_overlap", ...
    "GSP Infomax","NeuroMark", ...
    "Merged Functional-Domain Coverage: COMPASS GSP Infomax and NeuroMark", ...
    options);

[erbmNeuromarkFile,erbmNeuromarkStats] = make_pair_overlay( ...
    erbmUnion,neuromarkUnion,domains,abbreviations,coordinates,V, ...
    erbmNeuromarkColors, ...
    figureDirectory,mapDirectory,auditDirectory, ...
    "COMPASS_Neuromark_merged_domain_dice_sc", ...
    "COMPASS GSP ERBM","NeuroMark", ...
    "Merged Functional-Domain Coverage: COMPASS GSP ERBM and NeuroMark", ...
    options);

combinedFile = fullfile(figureDirectory, ...
    "COMPASS_merged_domain_pairwise_comparison.png");
make_dual_pair_overlay_montage( ...
    erbmInfomaxImages,infomaxNeuromarkImages,domains, ...
    erbmInfomaxStats,infomaxNeuromarkStats,erbmInfomaxColors, ...
    infomaxNeuromarkColors,combinedFile,options);

erbmInfomaxStats.Comparison(:) = "GSP ERBM vs GSP Infomax";
infomaxNeuromarkStats.Comparison(:) = "GSP Infomax vs NeuroMark";
erbmNeuromarkStats.Comparison(:) = "GSP ERBM vs NeuroMark";
statistics = [erbmInfomaxStats;infomaxNeuromarkStats;erbmNeuromarkStats];
statistics = movevars(statistics,"Comparison",'Before',1);
writetable(statistics,fullfile(dataDirectory, ...
    "merged_domain_overlay_statistics.csv"));

figureNames = [ ...
    "ERBMInfomaxOverlay"
    "InfomaxNeuromarkOverlay"
    "ERBMNeuromarkAppendixOverlay"
    "MainPairwiseOverlay"
    ];
uses = [ ...
    "Standalone GSP ERBM versus GSP Infomax overlay"
    "Standalone GSP Infomax versus NeuroMark overlay"
    "Appendix GSP ERBM versus NeuroMark overlay"
    "Main-text paired overlay"
    ];
files = [erbmInfomaxFile;infomaxNeuromarkFile; ...
    erbmNeuromarkFile;combinedFile];
Manifest = table(figureNames,uses,repmat("PNG",4,1),files, ...
    repmat("MATLAB",4,1), ...
    'VariableNames',{'Figure','Use','Format','File','GenerationClass'});
writetable(Manifest,fullfile(dataDirectory, ...
    "merged_domain_overlay_export_manifest.csv"));
save(fullfile(dataDirectory,"COMPASS_merged_domain_overlay_figure_data.mat"), ...
    'statistics','coordinates','domains','abbreviations','sourceDescription');

Outputs = struct();
Outputs.GeneratedAt = datetime('now','TimeZone','local');
Outputs.OutputRoot = options.OutputRoot;
Outputs.CoverageFile = options.CoverageFile;
Outputs.SourceDataFile = options.SourceDataFile;
Outputs.SourceDescription = sourceDescription;
Outputs.Statistics = statistics;
Outputs.Coordinates = coordinates;
Outputs.FigureFiles = struct( ...
    'ERBMInfomax',erbmInfomaxFile, ...
    'InfomaxNeuromark',infomaxNeuromarkFile, ...
    'ERBMNeuromark',erbmNeuromarkFile, ...
    'Pairwise',combinedFile);
Outputs.Manifest = Manifest;

fprintf('\nCOMPASS merged-domain overlay suite complete\n');
fprintf('  Figures: %s\n',figureDirectory);
fprintf('  Statistics and manifest: %s\n',dataDirectory);
end

function [domains,abbreviations,erbmUnion,infomaxUnion,neuromarkUnion,V, ...
        coordinates,sourceDescription] = load_overlay_inputs(options,environment)
if strlength(options.SourceDataFile) > 0
    assert(isfile(options.SourceDataFile), ...
        'COMPASS:PaperFigures:MissingOverlaySourceData', ...
        'Portable merged-domain source data were not found: %s', ...
        options.SourceDataFile);
    loaded = load(options.SourceDataFile,'OverlayData');
    assert(isfield(loaded,'OverlayData') && isstruct(loaded.OverlayData), ...
        'COMPASS:PaperFigures:InvalidOverlaySourceData', ...
        'Source-data file must contain a scalar OverlayData struct.');
    source = loaded.OverlayData;
    required = {'DomainOrder','DomainAbbrev','ERBMUnion', ...
        'InfoMaxUnion','NeuroMarkUnion','ReferenceNifti'};
    for fieldIndex = 1:numel(required)
        assert(isfield(source,required{fieldIndex}), ...
            'COMPASS:PaperFigures:InvalidOverlaySourceData', ...
            'OverlayData is missing %s.',required{fieldIndex});
    end
    domains = string(source.DomainOrder(:));
    abbreviations = string(source.DomainAbbrev(:));
    erbmUnion = logical(source.ERBMUnion);
    infomaxUnion = logical(source.InfoMaxUnion);
    neuromarkUnion = logical(source.NeuroMarkUnion);
    referenceNifti = fullfile(fileparts(options.SourceDataFile), ...
        string(source.ReferenceNifti));
    assert(isfile(referenceNifti), ...
        'COMPASS:PaperFigures:MissingOverlayReferenceNifti', ...
        'Portable overlay reference NIfTI was not found: %s',referenceNifti);
    V = icatb_spm_vol(char(referenceNifti));
    V = repmat(V(1),numel(domains),1);
    if isfield(source,'Coordinates') && ...
            isequal(size(source.Coordinates),[numel(domains) 3])
        coordinates = double(source.Coordinates);
    else
        coordinates = overlay_coordinates( ...
            erbmUnion,neuromarkUnion,V(1).mat,numel(domains));
    end
    sourceDescription = "portable paper source data";
else
    analysisPaths = make_COMPASS_analysis_paths(environment.OutputRoot);
    if strlength(options.CoverageFile) == 0
        options.CoverageFile = fullfile(analysisPaths.NeuromarkCoverage, ...
            "COMPASS_Neuromark_domain_coverage.mat");
    end
    assert(isfile(options.CoverageFile), ...
        'COMPASS:PaperFigures:MissingNeuromarkCoverage', ...
        'Saved NeuroMark coverage result was not found: %s', ...
        options.CoverageFile);
    loaded = load(options.CoverageFile,'Out');
    Out = loaded.Out;
    validate_saved_configuration(Out);
    erbmCoverage = Out.CoverageByRun.GSP_ERBM;
    infomaxCoverage = Out.CoverageByRun.GSP_InfoMax;
    neuromarkCoverage = Out.NeuromarkCoverage;
    domains = string(erbmCoverage.DomainOrder(:));
    abbreviations = string(erbmCoverage.DomainAbbrev(:));
    erbmUnion = logical(erbmCoverage.MergedSupport);
    infomaxUnion = logical(infomaxCoverage.MergedSupport);
    neuromarkUnion = logical(neuromarkCoverage.MergedSupport);

    catalog = make_COMPASS_dataset_catalog(environment);
    catalogIndex = find(string({catalog.Dataset}) == "GSP" & ...
        string({catalog.Algorithm}) == "ERBM",1);
    assert(~isempty(catalogIndex), ...
        'COMPASS:PaperFigures:MissingGSPERBMCatalogEntry', ...
        'The GSP ERBM component file is not registered in the catalog.');
    referenceComponentFile = string(catalog(catalogIndex).ic_file);
    V = icatb_spm_vol(char(referenceComponentFile));
    V = repmat(V(1),numel(domains),1);
    coordinates = overlay_coordinates( ...
        erbmUnion,neuromarkUnion,V(1).mat,numel(domains));
    sourceDescription = "saved full-analysis coverage result";
end

assert(isequal(size(erbmUnion),size(infomaxUnion),size(neuromarkUnion)), ...
    'Saved merged-domain support arrays differ in size.');
assert(size(erbmUnion,4) == numel(domains), ...
    'COMPASS:PaperFigures:OverlayDomainCount', ...
    'Merged support and domain-order dimensions differ.');
end

function coordinates = overlay_coordinates( ...
        erbmUnion,neuromarkUnion,affine,numberOfDomains)
% One coordinate set is used for every comparison so horizontal inspection
% of a domain never changes the displayed anatomical location.
coordinates = zeros(numberOfDomains,3);
for domainIndex = 1:numberOfDomains
    commonDisplaySupport = erbmUnion(:,:,:,domainIndex) | ...
        neuromarkUnion(:,:,:,domainIndex);
    coordinates(domainIndex,:) = maximum_support_coordinates( ...
        commonDisplaySupport,affine);
end
end

function validate_saved_configuration(Out)
requiredFields = {'CoverageByRun','NeuromarkCoverage', ...
    'DomainComparisonTable','Options'};
for fieldIndex = 1:numel(requiredFields)
    assert(isfield(Out,requiredFields{fieldIndex}), ...
        'Saved coverage result is missing %s.',requiredFields{fieldIndex});
end
assert(isfield(Out.CoverageByRun,'GSP_ERBM'), ...
    'Saved coverage result is missing GSP_ERBM.');
assert(isfield(Out.CoverageByRun,'GSP_InfoMax'), ...
    'Saved coverage result is missing GSP_InfoMax.');
assert(string(Out.Options.MergeMethod) == "union", ...
    'Merged-domain overlays require union-merged support maps.');
assert(abs(double(Out.Options.ZThreshold)-1.96) < 1e-12, ...
    'Merged-domain overlays require component support at |z| > 1.96.');
assert(string(Out.Options.ZThresholdOperator) == ">", ...
    'Merged-domain overlays require the strict |z| > 1.96 operator.');
end

function [figureFile,statistics,images] = make_pair_overlay( ...
    leftUnion,rightUnion,domains,abbreviations,coordinates,V,colors, ...
    figureDirectory,mapDirectory,auditDirectory,fileStem,leftLabel, ...
    rightLabel,titleText,options)

leftOnly = leftUnion & ~rightUnion;
rightOnly = rightUnion & ~leftUnion;
overlap = leftUnion & rightUnion;
mapFiles = struct();
mapFiles.LeftOnly = fullfile(mapDirectory,fileStem+"_left_only.nii");
mapFiles.RightOnly = fullfile(mapDirectory,fileStem+"_right_only.nii");
mapFiles.Overlap = fullfile(mapDirectory,fileStem+"_overlap.nii");
write_nifti(mapFiles.LeftOnly,V,single(leftOnly),leftLabel+" only");
write_nifti(mapFiles.RightOnly,V,single(rightOnly),rightLabel+" only");
write_nifti(mapFiles.Overlap,V,single(overlap), ...
    leftLabel+" and "+rightLabel+" overlapping support");

numberOfDomains = numel(domains);
images = cell(numberOfDomains,1);
leftVoxels = zeros(numberOfDomains,1);
rightVoxels = zeros(numberOfDomains,1);
overlapVoxels = zeros(numberOfDomains,1);
dice = zeros(numberOfDomains,1);
cardDirectory = fullfile(auditDirectory,fileStem);
if ~isfolder(cardDirectory), mkdir(cardDirectory); end
for domainIndex = 1:numberOfDomains
    images{domainIndex} = render_overlay_triptych( ...
        mapFiles,domainIndex,coordinates(domainIndex,:),colors);
    leftVoxels(domainIndex) = nnz(leftUnion(:,:,:,domainIndex));
    rightVoxels(domainIndex) = nnz(rightUnion(:,:,:,domainIndex));
    overlapVoxels(domainIndex) = nnz(overlap(:,:,:,domainIndex));
    denominator = leftVoxels(domainIndex)+rightVoxels(domainIndex);
    dice(domainIndex) = 2*overlapVoxels(domainIndex)/denominator;
    imwrite(images{domainIndex},fullfile(cardDirectory, ...
        abbreviations(domainIndex)+"_overlay.png"));
end

statistics = table(domains,abbreviations,coordinates(:,1),coordinates(:,2), ...
    coordinates(:,3),repmat(leftLabel,numberOfDomains,1), ...
    repmat(rightLabel,numberOfDomains,1),leftVoxels,rightVoxels, ...
    overlapVoxels,dice, ...
    'VariableNames',{'Domain','Abbrev','X_mm','Y_mm','Z_mm', ...
    'LeftLabel','RightLabel','LeftVoxels','RightVoxels', ...
    'OverlapVoxels','Dice'});

figureFile = fullfile(figureDirectory,fileStem+".png");
make_overlay_montage(images,domains,statistics,colors,figureFile,options, ...
    [leftLabel+" only",rightLabel+" only","Overlapping support"], ...
    titleText);
end

function write_nifti(fileName,V,data,description)
if isfile(fileName), delete(fileName); end
icatb_write_nifti_data(char(fileName),V,data,char(description));
end

function coordinates = maximum_support_coordinates(mask,affine)
scoresX = squeeze(sum(sum(mask,2),3));
scoresY = squeeze(sum(sum(mask,1),3));
scoresZ = squeeze(sum(sum(mask,1),2));
[~,x] = max(scoresX(:));
[~,y] = max(scoresY(:));
[~,z] = max(scoresZ(:));
world = affine*[x;y;z;1];
coordinates = world(1:3)';
end

function imageData = render_overlay_triptych(files,domainIndex,coordinates,colors)
fileList = {sprintf('%s,%d',files.LeftOnly,domainIndex), ...
    sprintf('%s,%d',files.RightOnly,domainIndex), ...
    sprintf('%s,%d',files.Overlap,domainIndex)};
colorMaps = {repmat(colors.Left,64,1), ...
    repmat(colors.Right,64,1),repmat(colors.Overlap,64,1)};
result = icatb_display_composite(fileList, ...
    'convert_to_zscores','no','image_values','positive', ...
    'threshold',0.5,'title','','coords',coordinates,'cmap',colorMaps);
% Slightly dim only the grayscale anatomical underlay. The categorical
% overlay pixels retain their specified saturated colors.
imageData = compact_GIFT_triptych( ...
    darken_grayscale_underlay(result.slices,0.78));
end

function adjusted = darken_grayscale_underlay(imageData,scale)
adjusted = imageData;
channelRange = max(imageData,[],3)-min(imageData,[],3);
grayscale = channelRange < 0.015;
for channel = 1:3
    values = adjusted(:,:,channel);
    values(grayscale) = values(grayscale).*scale;
    adjusted(:,:,channel) = values;
end
end

function compact = compact_GIFT_triptych(raw)
width = size(raw,2);
edges = round(linspace(1,width+1,4));
targetHeight = 250;
targetWidths = [305 265 265];
gapWidth = 6;
panels = cell(1,3);
for viewIndex = 1:3
    panel = raw(:,edges(viewIndex):edges(viewIndex+1)-1,:);
    panel = trim_dark_border(panel);
    panels{viewIndex} = fit_on_black( ...
        panel,targetHeight,targetWidths(viewIndex));
end
gap = zeros(targetHeight,gapWidth,size(raw,3),'like',raw);
compact = [panels{1} gap panels{2} gap panels{3}];
end

function trimmed = trim_dark_border(panel)
contentMask = any(panel > 0.025,3);
[rows,columns] = find(contentMask);
if isempty(rows)
    trimmed = panel;
    return
end
padding = 2;
trimmed = panel(max(1,min(rows)-padding):min(size(panel,1),max(rows)+padding), ...
    max(1,min(columns)-padding):min(size(panel,2),max(columns)+padding),:);
end

function fitted = fit_on_black(panel,targetHeight,targetWidth)
padding = 3;
scale = min((targetHeight-2*padding)/size(panel,1), ...
    (targetWidth-2*padding)/size(panel,2));
resized = imresize(panel,scale,'bicubic');
fitted = zeros(targetHeight,targetWidth,size(panel,3),'like',panel);
rowStart = floor((targetHeight-size(resized,1))/2)+1;
columnStart = floor((targetWidth-size(resized,2))/2)+1;
fitted(rowStart:rowStart+size(resized,1)-1, ...
    columnStart:columnStart+size(resized,2)-1,:) = resized;
end

function make_overlay_montage(images,domains,statistics,colors,fileName, ...
    options,legendLabels,titleText)
fig = figure('Visible',char(options.Visible),'Color','white');
style_COMPASS_figure(fig,WidthInches=14.0,HeightInches=12.0);
layout = tiledlayout(fig,4,2,'TileSpacing','compact','Padding','compact');
for domainIndex = 1:numel(domains)
    ax = nexttile(layout);
    image(ax,images{domainIndex});
    axis(ax,'image','off');
    title(ax,sprintf('%s   |   Dice = %.3f', ...
        domains(domainIndex),statistics.Dice(domainIndex)), ...
        'FontName','Arial','FontSize',14,'FontWeight','bold', ...
        'Color',colors.Text);
end
ax = nexttile(layout);
draw_vertical_legend(ax,colors,legendLabels);
title(layout,[titleText;" "], ...
    'FontName','Arial','FontSize',19,'FontWeight','bold', ...
    'Color',colors.Text);
exportgraphics(fig,fileName,'Resolution',options.PNGResolution);
close(fig);
end

function make_dual_pair_overlay_montage(leftImages,rightImages,domains, ...
    leftStatistics,rightStatistics,leftColors,rightColors,fileName,options)
fig = figure('Visible',char(options.Visible),'Color','white');
style_COMPASS_figure(fig,WidthInches=14.0,HeightInches=16.0);
layout = tiledlayout(fig,7,2,'TileSpacing','compact','Padding','compact');
layout.Position = [0.02 0.079 0.96 0.818];

annotation(fig,'textbox',[0.02 0.955 0.96 0.035], ...
    'String','Merged Functional-Domain Coverage', ...
    'FontName','Arial','FontSize',20,'FontWeight','bold', ...
    'Color',leftColors.Text,'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','EdgeColor','none');
annotation(fig,'textbox',[0.04 0.912 0.44 0.035], ...
    'String','GSP ERBM versus GSP Infomax', ...
    'FontName','Arial','FontSize',16,'FontWeight','bold', ...
    'Color',leftColors.Text,'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','EdgeColor','none');
annotation(fig,'textbox',[0.52 0.912 0.44 0.035], ...
    'String','GSP Infomax versus NeuroMark', ...
    'FontName','Arial','FontSize',16,'FontWeight','bold', ...
    'Color',leftColors.Text,'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','EdgeColor','none');

for domainIndex = 1:numel(domains)
    ax = nexttile(layout);
    image(ax,leftImages{domainIndex});
    axis(ax,'image','off');
    title(ax,sprintf('%s   |   Dice = %.3f', ...
        domains(domainIndex),leftStatistics.Dice(domainIndex)), ...
        'FontName','Arial','FontSize',16,'FontWeight','bold', ...
        'Color',leftColors.Text);

    ax = nexttile(layout);
    image(ax,rightImages{domainIndex});
    axis(ax,'image','off');
    title(ax,sprintf('%s   |   Dice = %.3f', ...
        domains(domainIndex),rightStatistics.Dice(domainIndex)), ...
        'FontName','Arial','FontSize',16,'FontWeight','bold', ...
        'Color',leftColors.Text);
end

ax = axes(fig,'Position',[0.028 0.023 0.444 0.053]);
draw_horizontal_legend(ax,leftColors, ...
    ["GSP ERBM only","GSP Infomax only","Shared support"]);
ax = axes(fig,'Position',[0.528 0.023 0.444 0.053]);
draw_horizontal_legend(ax,rightColors, ...
    ["GSP Infomax only","NeuroMark only","Shared support"]);
exportgraphics(fig,fileName,'Resolution',options.PNGResolution);
close(fig);
end

function colors = pair_colors(leftColor,rightColor,identityColors)
colors = struct('Left',leftColor,'Right',rightColor, ...
    'Overlap',identityColors.Overlap,'Text',identityColors.Text);
end

function rgb = hex_to_rgb(value)
value = erase(string(value),'#');
rgb = [hex2dec(extractBetween(value,1,2)), ...
       hex2dec(extractBetween(value,3,4)), ...
       hex2dec(extractBetween(value,5,6))]./255;
rgb = double(rgb);
end

function draw_vertical_legend(ax,colors,labels)
axis(ax,[0 1 0 1]); axis(ax,'off'); hold(ax,'on');
swatches = {colors.Left,colors.Right,colors.Overlap};
y = [0.69 0.49 0.29];
for legendIndex = 1:3
    rectangle(ax,'Position',[0.08 y(legendIndex) 0.10 0.10], ...
        'FaceColor',swatches{legendIndex},'EdgeColor','none');
    text(ax,0.22,y(legendIndex)+0.05,labels(legendIndex), ...
        'FontSize',14,'FontWeight','bold','Color',colors.Text, ...
        'VerticalAlignment','middle');
end
end

function draw_horizontal_legend(ax,colors,labels)
axis(ax,[0 1 0 1]); axis(ax,'off'); hold(ax,'on');
swatches = {colors.Left,colors.Right,colors.Overlap};
x = [0.11 0.54 0.32];
y = [0.72 0.72 0.29];
for legendIndex = 1:3
    rectangle(ax,'Position',[x(legendIndex) y(legendIndex)-0.09 0.055 0.18], ...
        'FaceColor',swatches{legendIndex},'EdgeColor','none');
    text(ax,x(legendIndex)+0.071,y(legendIndex),labels(legendIndex), ...
        'FontName','Arial','FontSize',13.5,'FontWeight','bold', ...
        'Color',colors.Text,'VerticalAlignment','middle');
end
end
