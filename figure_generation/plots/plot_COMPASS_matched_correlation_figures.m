function Figures = plot_COMPASS_matched_correlation_figures(Data,options)
%PLOT_COMPASS_MATCHED_CORRELATION_FIGURES Plot primary match distributions.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
Figures = struct();
Figures.WithinDataset = make_within_dataset_figure(Data,Style,options);
Figures.AcrossDataset = make_across_dataset_figure(Data,Style,options);
end

function fig = make_within_dataset_figure(Data,Style,options)
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Within-dataset Hungarian-matched spatial correlations');
style_COMPASS_figure(fig, ...
    WidthInches=14.5,HeightInches=7.0);
add_figure_heading(fig, ...
    "Within-dataset Hungarian-matched spatial correlations",Style);

ax = axes(fig,'Position',[0.085 0.115 0.35 0.75]);
hold(ax,'on');
add_threshold_band(ax,0.5,3.5,Data.MatchThreshold,Style);
for k = 1:numel(Data.WithinDatasetOrder)
    dataset = Data.WithinDatasetOrder(k);
    rows = Data.Assignments(Data.Assignments.Scope == "within-dataset" & ...
        Data.Assignments.DisplayLabel == dataset,:);
    summaryRow = Data.Summary(Data.Summary.Scope == "within-dataset" & ...
        Data.Summary.DisplayLabel == dataset,:);
    assert_single_distribution(rows,summaryRow,dataset);
    color = dataset_color(dataset,Style);
    add_box_distribution(ax,k,rows.AbsSpatialCorr,color,Style);
    add_accepted_label(ax,k,double(summaryRow.AcceptedPairs), ...
        double(summaryRow.AssignedPairs),Style);
end
finish_correlation_axes(ax,Data.WithinDatasetOrder,Data.MatchThreshold,Style);
ylabel(ax,'Absolute spatial correlation, |r|', ...
    'FontWeight','bold');
hold(ax,'off');
add_within_dataset_pair_examples(fig,Data,Style);
end

function fig = make_across_dataset_figure(Data,Style,options)
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Across-dataset Hungarian-matched spatial correlations');
style_COMPASS_figure(fig, ...
    WidthInches=14.5,HeightInches=8.2);
add_figure_heading(fig, ...
    "Across-dataset Hungarian-matched spatial correlations",Style);

positions = [0.085 0.665 0.39 0.200; 0.56 0.665 0.405 0.200];
for a = 1:numel(Data.AlgorithmOrder)
    algorithm = Data.AlgorithmOrder(a);
    ax = axes(fig,'Position',positions(a,:));
    hold(ax,'on');
    add_threshold_band(ax,0.5,3.5,Data.MatchThreshold,Style);
    for k = 1:numel(Data.AcrossDatasetPairOrder)
        pair = Data.AcrossDatasetPairOrder(k);
        rows = Data.Assignments(Data.Assignments.Scope == "across-dataset" & ...
            Data.Assignments.DatasetPair == pair & ...
            Data.Assignments.Algorithm == algorithm,:);
        summaryRow = Data.Summary(Data.Summary.Scope == "across-dataset" & ...
            Data.Summary.DatasetPair == pair & ...
            Data.Summary.Algorithm == algorithm,:);
        assert_single_distribution(rows,summaryRow,pair + " " + algorithm);
        color = dataset_pair_color(pair,Style);
        add_box_distribution(ax,k,rows.AbsSpatialCorr,color,Style);
        add_accepted_label(ax,k,double(summaryRow.AcceptedPairs), ...
            double(summaryRow.AssignedPairs),Style);
    end
    finish_correlation_axes(ax,Data.AcrossDatasetPairOrder, ...
        Data.MatchThreshold,Style);
    algorithmTitle = title(ax,char(replace(algorithm,"InfoMax","Infomax")), ...
        'Color',darken(algorithm_color(algorithm,Style),0.78), ...
        'FontWeight','bold','FontSize',matched_font("panel"));
    algorithmTitle.Units = 'normalized';
    algorithmTitle.Position(1:2) = [0.02 1.14];
    algorithmTitle.HorizontalAlignment = 'left';
    if a == 1
        ylabel(ax,'Spatial |r|', ...
            'FontWeight','bold');
    end
    hold(ax,'off');
end
add_across_dataset_pair_examples(fig,Data,Style);
end

function add_within_dataset_pair_examples(fig,Data,Style)
centerX = 0.715;
baseY = [0.632 0.358 0.084];
panelWidth = 0.50;
annotation(fig,'textbox',[0.49 0.887 0.46 0.041], ...
    'String','Example pairs closest to the median |r|', ...
    'EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',matched_font("panel"),'FontWeight','bold', ...
    'Color',Style.Neutral.Text,'Margin',0);
for k = 1:numel(Data.WithinDatasetOrder)
    dataset = Data.WithinDatasetOrder(k);
    pair = Data.MedianPairs(Data.MedianPairs.Scope == "within-dataset" & ...
        Data.MedianPairs.DisplayLabel == dataset,:);
    assert(height(pair) == 1,'Expected one median pair for %s.',dataset);
    add_pair_panel(fig,pair,centerX,baseY(k),panelWidth, ...
        dataset_color(dataset,Style),"algorithm",dataset, ...
        Data.MatchThreshold,Style);
end
annotation(fig,'textbox',[0.465 0.028 0.50 0.037], ...
    'String','Observed pair nearest the median of all 100 assignments', ...
    'EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',matched_font("small"),'FontWeight','bold', ...
    'Color',Style.Neutral.Text,'Margin',0);
end

function add_across_dataset_pair_examples(fig,Data,Style)
columnCenters = [0.19 0.50 0.81];
rowBases = [0.365 0.075];
for a = 1:numel(Data.AlgorithmOrder)
    algorithm = Data.AlgorithmOrder(a);
    rowHeadingY = rowBases(a)+0.205;
    annotation(fig,'textbox',[0.075 rowHeadingY 0.895 0.035], ...
        'String',char(replace(algorithm,"InfoMax","Infomax") + ...
        " example pairs closest to the median |r|"), ...
        'EdgeColor','none', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',matched_font("panel"),'FontWeight','bold', ...
        'Color',darken(algorithm_color(algorithm,Style),0.78),'Margin',0);
    for k = 1:numel(Data.AcrossDatasetPairOrder)
        datasetPair = Data.AcrossDatasetPairOrder(k);
        pair = Data.MedianPairs(Data.MedianPairs.Scope == "across-dataset" & ...
            Data.MedianPairs.DatasetPair == datasetPair & ...
            Data.MedianPairs.Algorithm == algorithm,:);
        assert(height(pair) == 1, ...
            'Expected one median pair for %s %s.',datasetPair,algorithm);
        add_pair_panel(fig,pair,columnCenters(k),rowBases(a),0.285, ...
            dataset_pair_color(datasetPair,Style),"dataset",datasetPair, ...
            Data.MatchThreshold,Style);
    end
end
annotation(fig,'line',[0.075 0.97],[0.325 0.325], ...
    'Color',[0.82 0.84 0.85],'LineWidth',0.8);
end

function add_pair_panel(fig,pair,centerX,baseY,panelWidth,borderColor, ...
    labelMode,contextLabel,threshold,Style)
mapGap = 0.010;
mapWidth = (panelWidth-mapGap)/2;
figurePosition = get(fig,'Position');
figureRatio = figurePosition(3)/figurePosition(4);
imageInfo = imfinfo(pair.ImageA(1));
imageRatio = imageInfo.Width/imageInfo.Height;
mapHeight = mapWidth*figureRatio/imageRatio;
leftX = centerX-panelWidth/2;
rightX = leftX+mapWidth+mapGap;

add_map_image(fig,pair.ImageA(1),[leftX baseY mapWidth mapHeight],Style);
add_map_image(fig,pair.ImageB(1),[rightX baseY mapWidth mapHeight],Style);

labelA = component_label(pair.RunA(1),pair.IC_A(1),labelMode);
labelB = component_label(pair.RunB(1),pair.IC_B(1),labelMode);
labelY = baseY+mapHeight+0.006;
labelHeight = 0.043;
annotation(fig,'textbox',[leftX labelY mapWidth labelHeight], ...
    'String',char(labelA),'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name),'FontSize',matched_font("annotation"), ...
    'FontWeight','bold','Color',Style.Neutral.Text,'Margin',0);
annotation(fig,'textbox',[rightX labelY mapWidth labelHeight], ...
    'String',char(labelB),'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name),'FontSize',matched_font("annotation"), ...
    'FontWeight','bold','Color',Style.Neutral.Text,'Margin',0);

if logical(pair.AcceptedMatch(1))
    statusText = sprintf('%s, |r| = %.3f', ...
        contextLabel,pair.AbsSpatialCorr(1));
    statusColor = Style.Neutral.Text;
else
    statusText = sprintf('%s, |r| = %.3f (<%.2f)', ...
        contextLabel,pair.AbsSpatialCorr(1),threshold);
    statusColor = darken(Style.Color.Red,0.74);
end
statusY = labelY+labelHeight+0.003;
statusHeight = 0.039;
annotation(fig,'textbox',[leftX statusY panelWidth statusHeight], ...
    'String',statusText,'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name),'FontSize',matched_font("annotation"), ...
    'FontWeight','bold','Color',statusColor,'Margin',0);
annotation(fig,'rectangle',[leftX-0.006 baseY-0.008 ...
    panelWidth+0.012 statusY+statusHeight-baseY+0.010], ...
    'Color',borderColor,'LineWidth',1.3);
end

function add_map_image(fig,imageFile,position,Style)
if ~isfile(imageFile)
    error('COMPASS:MissingMedianPairImage', ...
        'Median-pair map was not found: %s',imageFile);
end
ax = axes(fig,'Position',position);
image(ax,imread(imageFile));
axis(ax,'image','off');
ax.Color = [0 0 0];
annotation(fig,'rectangle',position,'Color',Style.Neutral.Text, ...
    'LineWidth',0.6);
end

function label = component_label(runKey,componentIndex,labelMode)
parts = split(runKey,"_");
if labelMode == "algorithm"
    prefix = parts(end);
else
    prefix = parts(1);
end
prefix = replace(prefix,"InfoMax","Infomax");
label = prefix + " IC" + compose('%d',componentIndex);
end

function add_figure_heading(fig,titleText,Style)
annotation(fig,'textbox',[0.04 0.932 0.92 0.056], ...
    'String',char(titleText),'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',matched_font("figure"),'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

function add_threshold_band(ax,xMin,xMax,threshold,Style)
patch(ax,[xMin xMax xMax xMin],[0 0 threshold threshold], ...
    Style.Color.Red,'FaceAlpha',0.035,'EdgeColor','none', ...
    'HandleVisibility','off');
line(ax,[xMin xMax],[threshold threshold], ...
    'Color',darken(Style.Color.Red,0.74),'LineStyle','--', ...
    'LineWidth',1.9,'HandleVisibility','off');
end

function add_box_distribution(ax,x,y,color,Style)
y = double(y(:));
n = numel(y);
jitter = deterministic_jitter(n,0.19);
scatter(ax,x+jitter,y,16,color,'filled', ...
    'MarkerFaceAlpha',0.29,'MarkerEdgeAlpha',0.24, ...
    'HandleVisibility','off');
medianColor = [1 1 1];
if luminance(color) > 0.62
    medianColor = Style.Neutral.Text;
end
boxchart(ax,repmat(x,n,1),y, ...
    'BoxWidth',0.48,'BoxFaceColor',color,'BoxFaceAlpha',0.68, ...
    'BoxEdgeColor',darken(color,0.72), ...
    'BoxMedianLineColor',medianColor, ...
    'WhiskerLineColor',darken(color,0.72), ...
    'LineWidth',1.40,'MarkerStyle','none', ...
    'HandleVisibility','off');
end

function add_accepted_label(ax,x,nAccepted,nAssigned,Style)
text(ax,x,1.025,sprintf('%d/%d',nAccepted,nAssigned), ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',matched_font("annotation"),'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

function finish_correlation_axes(ax,labels,threshold,Style)
ax.XLim = [0.5,numel(labels)+0.5];
ax.YLim = [0,1.075];
ax.XTick = 1:numel(labels);
ax.XTickLabel = cellstr(labels);
ax.YTick = 0:0.2:1;
ax.YGrid = 'on';
ax.XGrid = 'off';
style_COMPASS_axes(ax,FontSize=matched_font("tick"));
ax.GridLineStyle = '-';
ax.FontWeight = 'bold';
ax.LineWidth = 1.6;
ax.XColor = Style.Neutral.Text;
ax.YColor = Style.Neutral.Text;
ax.GridColor = Style.Neutral.Axis;
ax.GridAlpha = 0.23;
ax.YLabel.FontWeight = 'bold';
ax.XLabel.FontSize = matched_font("axis");
ax.YLabel.FontSize = matched_font("axis");
ax.Title.FontWeight = 'bold';
ax.Title.FontSize = matched_font("panel");
setappdata(ax,'COMPASSMatchThreshold',threshold);
end

function fontSize = matched_font(role)
% Typography is scaled for the large export canvas so that labels remain
% readable after the figure is reduced to full manuscript-page width.
switch string(role)
    case "figure"
        fontSize = 25;
    case "panel"
        fontSize = 22;
    case "axis"
        fontSize = 22;
    case "tick"
        fontSize = 20;
    case "annotation"
        fontSize = 19;
    case "small"
        fontSize = 16;
    otherwise
        error('COMPASS:UnknownMatchedFigureFontRole', ...
            'Unknown matched-figure font role: %s',role);
end
end

function jitter = deterministic_jitter(n,width)
if n <= 1
    jitter = zeros(n,1);
    return
end
sequence = mod((0:n-1)'*37,n) ./ (n-1);
jitter = width*(2*sequence-1);
end

function assert_single_distribution(rows,summaryRow,label)
if height(rows) ~= 100 || height(summaryRow) ~= 1
    error('COMPASS:InvalidCorrelationFigureGroup', ...
        '%s expected 100 assignments and one summary row.',label);
end
end

function color = dataset_color(name,Style)
index = find(Style.Dataset.Names == name,1);
if isempty(index), error('Unknown dataset color: %s',name); end
color = Style.Dataset.Colors(index,:);
end

function color = dataset_pair_color(name,Style)
index = find(Style.DatasetPair.Names == name,1);
if isempty(index), error('Unknown dataset-pair color: %s',name); end
color = Style.DatasetPair.Colors(index,:);
end

function color = algorithm_color(name,Style)
index = find(Style.Algorithm.Names == name,1);
if isempty(index), error('Unknown algorithm color: %s',name); end
color = Style.Algorithm.Colors(index,:);
end

function value = luminance(color)
value = 0.2126*color(1) + 0.7152*color(2) + 0.0722*color(3);
end

function output = darken(color,factor)
output = max(0,min(1,double(color)*factor));
end
