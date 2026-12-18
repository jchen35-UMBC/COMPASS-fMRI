function fig = plot_COMPASS_priority_with_representatives(Data,imageDirectory,options)
%PLOT_COMPASS_PRIORITY_WITH_REPRESENTATIVES Add GSP ERBM map callouts.

arguments
    Data struct
    imageDirectory (1,1) string
    options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "off"
    options.ViewMode (1,1) string {mustBeMember(options.ViewMode,["orthogonal","axial"])} = "orthogonal"
end

Style = make_COMPASS_figure_style();
classLabels = ["A" "B" "C" "D" "E"];
examples = Data.Representatives;
componentIds = examples.IC.';
classes = extractBefore(string(examples.PriorityClass),':').';
assert(isequal(classes,classLabels),'Expected one GSP ERBM example per priority class.');
tierLabels = string(examples.TissueTier)+" / "+string(examples.SpatialTier)+" / "+string(examples.TemporalTier);
gspERBM = Data.RunTable.RunKey == "GSP_ERBM";
classPercent = 100*Data.PriorityCounts(gspERBM,:)/sum(Data.PriorityCounts(gspERBM,:));
segmentCenters = cumsum(classPercent)-classPercent/2;

fig = figure('Visible',char(options.Visible),'Color',[1 1 1]);
if options.ViewMode == "orthogonal"
    figureHeight = 4.2;
    chartPosition = [0.15 0.35 0.81 0.38];
    legendY = 0.825;
else
    figureHeight = 6.8;
    chartPosition = [0.15 0.43 0.81 0.36];
    legendY = 0.845;
end
style_COMPASS_figure(fig,WidthInches=12.8,HeightInches=figureHeight);

ax = axes(fig,'Position',chartPosition);
Plot = plot_COMPASS_stacked_distribution(ax,Data.PriorityCounts, ...
    "Class " + Data.PriorityLabels,Style.Priority.Colors,Data.RunLabels, ...
    Orientation="horizontal",Title="", ...
    ValueFontSize=14,TickFontSize=16);
ax.XAxisLocation = 'top';

annotation(fig,'textbox',[0.15 0.925 0.81 0.060], ...
    'String','Priority class distribution', ...
    'FontName',char(Style.Font.Name),'FontSize',20, ...
    'FontWeight','bold','Color',Style.Neutral.Text, ...
    'HorizontalAlignment','left','VerticalAlignment','middle', ...
    'EdgeColor','none','Margin',0);

Plot.Legend.Units = 'normalized';
Plot.Legend.FontSize = 15;
if isprop(Plot.Legend,'ItemTokenSize')
    Plot.Legend.ItemTokenSize = [18 11];
end
legendPosition = Plot.Legend.Position;
legendPosition(1) = chartPosition(1) + ...
    (chartPosition(3)-legendPosition(3))/2;
legendPosition(2) = legendY;
Plot.Legend.Position = legendPosition;

% Emphasize the row from which the representative components were drawn.
hold(ax,'on');
rectangle(ax,'Position',[0 0.65 100 0.70], ...
    'EdgeColor',Style.Neutral.Text,'LineWidth',1.0, ...
    'LineStyle','-','Clipping','on');
hold(ax,'off');

thumbnailCenters = [0.17 0.335 0.50 0.665 0.83];
if options.ViewMode == "orthogonal"
    thumbnailWidth = 0.16;
    thumbnailHeight = 0.142;
    thumbnailY = 0.040;
    labelY = 0.192;
    labelHeight = 0.100;
else
    thumbnailWidth = 0.115;
    thumbnailHeight = 0.145;
    thumbnailY = 0.052;
    labelY = thumbnailY + thumbnailHeight + 0.012;
    labelHeight = 0.054;
end

for classIndex = 1:numel(classLabels)
    imageFile = fullfile(imageDirectory, ...
        "GSP_ERBM_SC" + componentIds(classIndex) + ".png");
    assert(isfile(imageFile),"Missing representative image: %s",imageFile);
    imageData = crop_GIFT_panel(imread(imageFile),options.ViewMode);

    imagePosition = [thumbnailCenters(classIndex)-thumbnailWidth/2, ...
        thumbnailY,thumbnailWidth,thumbnailHeight];
    imageAxes = axes(fig,'Position',imagePosition);
    image(imageAxes,imageData);
    axis(imageAxes,'image','off');
    imageAxes.Color = [0 0 0];

    annotation(fig,'rectangle',imagePosition, ...
        'Color',Style.Priority.Colors(classIndex,:), ...
        'LineWidth',2.0);
    annotation(fig,'textbox', ...
        [thumbnailCenters(classIndex)-0.075 labelY 0.15 labelHeight], ...
        'String',sprintf('%s  |  IC%d\nT / S / TC: %s', ...
        classLabels(classIndex),componentIds(classIndex),tierLabels(classIndex)), ...
        'FontName',char(Style.Font.Name),'FontSize',12, ...
        'FontWeight','bold','Color',Style.Neutral.Text, ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'EdgeColor','none','Margin',0);

    targetX = chartPosition(1) + chartPosition(3)*segmentCenters(classIndex)/100;
    targetY = chartPosition(2) + chartPosition(4)*(1-0.5)/6;
    annotation(fig,'arrow', ...
        [thumbnailCenters(classIndex) targetX], ...
        [labelY+labelHeight targetY], ...
        'Color',Style.Priority.Colors(classIndex,:),'LineWidth',1.3, ...
        'HeadLength',5,'HeadWidth',5);
end
end

function cropped = crop_GIFT_panel(imageData,viewMode)
% Remove the embedded GIFT title, coordinate labels, and colorbar while
% retaining a consistent field for every component.
height = size(imageData,1);
width = size(imageData,2);
if viewMode == "orthogonal"
    % Extract the three anatomical views separately, trim their unused
    % black borders, and rebuild a close-set triptych. This avoids carrying
    % the large gaps built into the full-screen GIFT capture.
    rowStart = max(1,round(0.37*height));
    rowEnd = min(height,round(0.58*height));
    columnFractions = [0.11 0.35; 0.42 0.64; 0.70 0.91];
    targetWidths = [220 190 190];
    targetHeight = 180;
    gapWidth = 6;
    panels = cell(1,3);
    for viewIndex = 1:3
        columnStart = max(1,round(columnFractions(viewIndex,1)*width));
        columnEnd = min(width,round(columnFractions(viewIndex,2)*width));
        panel = imageData(rowStart:rowEnd,columnStart:columnEnd,:);
        panel = trim_dark_border(panel);
        panels{viewIndex} = fit_on_black(panel,targetHeight,targetWidths(viewIndex));
    end
    gap = zeros(targetHeight,gapWidth,size(imageData,3),'like',imageData);
    cropped = [panels{1} gap panels{2} gap panels{3}];
else
    rowStart = max(1,round(0.39*height));
    rowEnd = min(height,round(0.575*height));
    columnStart = max(1,round(0.705*width));
    columnEnd = min(width,round(0.90*width));
    cropped = imageData(rowStart:rowEnd,columnStart:columnEnd,:);
end
end

function trimmed = trim_dark_border(panel)
contentMask = any(panel > 18,3);
[rows,columns] = find(contentMask);
if isempty(rows)
    trimmed = panel;
    return
end
padding = 3;
rowStart = max(1,min(rows)-padding);
rowEnd = min(size(panel,1),max(rows)+padding);
columnStart = max(1,min(columns)-padding);
columnEnd = min(size(panel,2),max(columns)+padding);
trimmed = panel(rowStart:rowEnd,columnStart:columnEnd,:);
end

function fitted = fit_on_black(panel,targetHeight,targetWidth)
padding = 4;
usableHeight = targetHeight - 2*padding;
usableWidth = targetWidth - 2*padding;
scale = min(usableHeight/size(panel,1),usableWidth/size(panel,2));
resized = imresize(panel,scale,'bicubic');
fitted = zeros(targetHeight,targetWidth,size(panel,3),'like',panel);
rowStart = floor((targetHeight-size(resized,1))/2)+1;
columnStart = floor((targetWidth-size(resized,2))/2)+1;
fitted(rowStart:rowStart+size(resized,1)-1, ...
    columnStart:columnStart+size(resized,2)-1,:) = resized;
end
