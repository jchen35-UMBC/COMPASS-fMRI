function fig = plot_COMPASS_representative_template_montage(imageDirectory,options)
%PLOT_COMPASS_REPRESENTATIVE_TEMPLATE_MONTAGE Format seven domain examples.
% The source files are the manually exported GIFT orthogonal-view PNGs.
% This function removes the internal GIFT filename and excess black border,
% but it does not alter, recolor, threshold, or rescale the spatial maps.

arguments
    imageDirectory (1,1) string
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
domains = ["Subcortical";"Auditory";"Sensorimotor";"Visual"; ...
    "Cognitive control";"Default mode";"Cerebellar"];
bankVolumes = [16;21;40;20;17;9;35];
sourceICs = [36;43;71;42;37;25;65];
priorityClasses = ["D";"A";"A";"A";"A";"A";"D"];

fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Representative COMPASS-selected spatial priors');
style_COMPASS_figure(fig,WidthInches=Style.Figure.FullWidthInches, ...
    HeightInches=7.80);

panelWidth = 0.44;
panelHeight = 0.185;
xLeft = 0.04;
xRight = 0.52;
xCenter = 0.28;
yPositions = [0.755 0.515 0.275 0.035];
xPositions = [xLeft xRight xLeft xRight xLeft xRight xCenter];
rowIndices = [1 1 2 2 3 3 4];

for q = 1:numel(domains)
    sourceFile = fullfile(imageDirectory,sprintf( ...
        'COMPASS_Selected_54_%d.png',bankVolumes(q)));
    assert(isfile(sourceFile), ...
        'COMPASS:PaperFigures:MissingRepresentativeTemplateImage', ...
        'Missing representative-template screenshot: %s',sourceFile);

    rawImage = imread(sourceFile);
    croppedImage = crop_GIFT_orthogonal_view(rawImage);
    x = xPositions(q);
    y = yPositions(rowIndices(q));

    annotation(fig,'textbox',[x y+panelHeight+0.021 panelWidth 0.025], ...
        'String',domains(q),'EdgeColor','none', ...
        'BackgroundColor','none','Color',[0 0 0], ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Margin',0, ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.PanelTitle+0.5,'FontWeight','bold');
    annotation(fig,'textbox',[x y+panelHeight+0.002 panelWidth 0.020], ...
        'String',sprintf('GSP ERBM IC%d  |  Class %s', ...
        sourceICs(q),priorityClasses(q)), ...
        'EdgeColor','none','BackgroundColor','none', ...
        'Color',[0 0 0], ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Margin',0,'FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.Annotation+0.5,'FontWeight','normal');
    annotation(fig,'line',[x x+panelWidth], ...
        [y+panelHeight-0.001 y+panelHeight-0.001], ...
        'Color',[0.72 0.74 0.77],'LineWidth',0.8);

    ax = axes(fig,'Position',[x y panelWidth panelHeight], ...
        'Color','black');
    image(ax,croppedImage);
    axis(ax,'image');
    axis(ax,'off');
    annotation(fig,'rectangle',[x y panelWidth panelHeight], ...
        'Color',[0.72 0.74 0.77],'LineWidth',0.65);
end
end

function croppedImage = crop_GIFT_orthogonal_view(rawImage)
% Ignore the upper part of the screenshot containing the GIFT filename,
% then find the nonblack content holding the brain views and color scale.
if ismatrix(rawImage)
    rawImage = repmat(rawImage,1,1,3);
elseif size(rawImage,3) > 3
    rawImage = rawImage(:,:,1:3);
end

height = size(rawImage,1);
width = size(rawImage,2);
firstAllowedRow = max(1,round(0.28*height));
contentMask = max(rawImage,[],3) > 20;
contentMask(1:firstAllowedRow-1,:) = false;
[rows,columns] = find(contentMask);
assert(~isempty(rows), ...
    'COMPASS:PaperFigures:EmptyRepresentativeTemplateImage', ...
    'No nonblack orthogonal-view content was detected.');

horizontalMargin = max(8,round(0.015*width));
verticalMargin = max(8,round(0.015*height));
rowStart = max(firstAllowedRow,min(rows)-verticalMargin);
rowEnd = min(height,max(rows)+verticalMargin);
columnStart = max(1,min(columns)-horizontalMargin);
columnEnd = min(width,max(columns)+horizontalMargin);
croppedImage = rawImage(rowStart:rowEnd,columnStart:columnEnd,:);
end
