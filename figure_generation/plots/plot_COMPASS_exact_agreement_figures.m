function Figures = plot_COMPASS_exact_agreement_figures(Data,options)
%PLOT_COMPASS_EXACT_AGREEMENT_FIGURES Plot comparison and pooled agreement rates.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
Figures = struct();
Figures.WithinDataset = make_within_dataset_figure(Data,Style,options);
Figures.AcrossDataset = make_across_dataset_figure(Data,Style,options);
if isfield(Data,'PooledByCutoff')
    Figures.PooledByCutoff = make_pooled_cutoff_figure(Data,Style,options);
end
end

function fig = make_within_dataset_figure(Data,Style,options)
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Within-dataset exact characterization agreement');
style_COMPASS_figure(fig, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=4.35);
add_heading(fig,"Within-dataset exact characterization agreement",Style);

ax = axes(fig,'Position',[0.18 0.20 0.77 0.68]);
values = nan(numel(Data.MeasureOrder),numel(Data.WithinDatasetOrder));
accepted = nan(1,numel(Data.WithinDatasetOrder));
for d = 1:numel(Data.WithinDatasetOrder)
    dataset = Data.WithinDatasetOrder(d);
    rows = select_measure_rows(Data.PerComparison,Data.MeasureOrder, ...
        Data.PerComparison.Dataset==dataset & ...
        Data.PerComparison.Scope=="Within dataset");
    values(:,d) = rows.ExactAgreementPercent;
    accepted(d) = unique_scalar(rows.AcceptedPairs,dataset+" accepted pairs");
end

colors = zeros(numel(Data.WithinDatasetOrder),3);
legendLabels = strings(1,numel(Data.WithinDatasetOrder));
for d = 1:numel(Data.WithinDatasetOrder)
    colors(d,:) = dataset_color(Data.WithinDatasetOrder(d),Style);
    legendLabels(d) = sprintf('%s (n=%d)', ...
        Data.WithinDatasetOrder(d),accepted(d));
end
points = add_grouped_horizontal_dots(ax,values,colors,Style, ...
    LabelGap=1.8,RowSpread=0.28,RightLabelLimit=89);
finish_agreement_axes(ax,Data.MeasureLabels,Style);
lgd = legend(ax,points,cellstr(legendLabels),'Location','southoutside', ...
    'Orientation','horizontal','Box','off', ...
    'FontName',char(Style.Font.Name),'FontSize',Style.Font.Legend);
lgd.FontWeight = 'bold';
lgd.TextColor = Style.Neutral.Text;
end

function fig = make_across_dataset_figure(Data,Style,options)
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Across-dataset exact characterization agreement');
style_COMPASS_figure(fig, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=4.35);
add_heading(fig,"Across-dataset exact characterization agreement",Style);

positions = [0.16 0.25 0.33 0.61; 0.61 0.25 0.33 0.61];
pairColors = zeros(numel(Data.AcrossDatasetPairOrder),3);
for p = 1:numel(Data.AcrossDatasetPairOrder)
    pairColors(p,:) = dataset_pair_color( ...
        Data.AcrossDatasetPairOrder(p),Style);
end

firstPoints = gobjects(0);
for a = 1:numel(Data.AlgorithmOrder)
    algorithm = Data.AlgorithmOrder(a);
    values = nan(numel(Data.MeasureOrder), ...
        numel(Data.AcrossDatasetPairOrder));
    accepted = nan(1,numel(Data.AcrossDatasetPairOrder));
    for p = 1:numel(Data.AcrossDatasetPairOrder)
        pair = Data.AcrossDatasetPairOrder(p);
        rows = select_measure_rows(Data.PerComparison,Data.MeasureOrder, ...
            Data.PerComparison.DatasetPair==pair & ...
            Data.PerComparison.Algorithm==algorithm & ...
            Data.PerComparison.Scope=="Across datasets");
        values(:,p) = rows.ExactAgreementPercent;
        accepted(p) = unique_scalar(rows.AcceptedPairs, ...
            pair+" "+algorithm+" accepted pairs");
    end
    ax = axes(fig,'Position',positions(a,:));
    points = add_grouped_horizontal_dots(ax,values,pairColors,Style, ...
        LabelGap=3.2,RowSpread=0.28,RightLabelLimit=83);
    finish_agreement_axes(ax,Data.MeasureLabels,Style);
    xlabel(ax,'');
    title(ax,char(replace(algorithm,"InfoMax","Infomax")), ...
        'Color',algorithm_color(algorithm,Style), ...
        'FontWeight','bold','FontSize',Style.Font.PanelTitle+1);
    if a == 2
        ax.YTickLabel = [];
    else
        firstPoints = points;
    end
end

legendLabels = Data.AcrossDatasetPairOrder;
lgd = legend(firstPoints,cellstr(legendLabels),'Orientation','horizontal', ...
    'Box','off','FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.Legend);
lgd.Position = [0.30 0.025 0.40 0.04];
lgd.FontWeight = 'bold';
lgd.TextColor = Style.Neutral.Text;
annotation(fig,'textbox',[0.20 0.105 0.60 0.05], ...
    'String','Exact agreement among valid accepted pairs (%)', ...
    'EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.AxisLabel,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

function fig = make_pooled_cutoff_figure(Data,Style,options)
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Pooled exact agreement by spatial-correlation cutoff');
style_COMPASS_figure(fig, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=3.25);

groupLabels = ["Met cutoff","Below cutoff"];
pooled = Data.PooledByCutoff;
values = nan(numel(Data.MeasureOrder),numel(groupLabels));
legendLabels = strings(size(groupLabels));
for g = 1:numel(groupLabels)
    rows = select_measure_rows(pooled,Data.MeasureOrder,pooled.CutoffGroup==groupLabels(g));
    values(:,g) = rows.ExactAgreementPercent;
    n = unique_scalar(rows.AssignedPairs,groupLabels(g)+" pairs");
    legendLabels(g) = sprintf('%s (n = %d)',groupLabels(g),n);
end
ax = axes(fig,'Position',[0.21 0.27 0.73 0.60]);
colors = [Style.Measure.Primary;Style.Measure.Secondary];
points = add_grouped_horizontal_dots(ax,values,colors,Style, ...
    Markers=["o","d"],LabelGap=1.8);
finish_agreement_axes(ax,Data.MeasureLabels,Style);
ax.YGrid = 'off';
ax.Layer = 'bottom';
ax.GridColor = Style.Neutral.Grid;
ax.GridAlpha = 0.60;
xlabel(ax,'Exact agreement (%)','FontWeight','bold');
title(ax,'Exact COMPASS agreement by spatial-correlation cutoff', ...
    'FontSize',Style.Font.FigureTitle,'FontWeight','bold');
lgd = legend(ax,points,cellstr(legendLabels),'Orientation','horizontal', ...
    'Box','off','FontName',char(Style.Font.Name),'FontSize',Style.Font.Legend);
lgd.Position = [0.29 0.075 0.54 0.05];
lgd.FontWeight = 'bold';
lgd.TextColor = Style.Neutral.Text;
end

function points = add_grouped_horizontal_dots(ax,values,colors,Style,options)
arguments
    ax
    values double
    colors double
    Style (1,1) struct
    options.Markers string = repmat("o",1,size(values,2))
    options.LabelGap (1,1) double = 1.15
    options.RowSpread (1,1) double = 0.19
    options.RightLabelLimit (1,1) double = 92
end

hold(ax,'on');
seriesCount = size(values,2);
offsets = linspace(-options.RowSpread,options.RowSpread,seriesCount);
points = gobjects(seriesCount,1);
for s = 1:seriesCount
    y = (1:size(values,1))'+offsets(s);
    points(s) = scatter(ax,values(:,s),y,58,colors(s,:),char(options.Markers(s)),'filled', ...
        'MarkerEdgeColor',darken(colors(s,:),0.68), ...
        'LineWidth',1.0);
    for m = 1:size(values,1)
        x = values(m,s);
        if ~isfinite(x), continue; end
        if x >= options.RightLabelLimit
            labelX = x-options.LabelGap;
            alignment = 'right';
        else
            labelX = x+options.LabelGap;
            alignment = 'left';
        end
        text(ax,labelX,y(m),sprintf('%.1f%%',x), ...
            'HorizontalAlignment',alignment, ...
            'VerticalAlignment','middle', ...
            'FontName',char(Style.Font.Name), ...
            'FontSize',Style.Font.Annotation+0.5,'FontWeight','bold', ...
            'Color',Style.Neutral.Text,'Clipping','on');
    end
end
hold(ax,'off');
end

function finish_agreement_axes(ax,measureLabels,Style)
ax.XLim = [0 100];
ax.XTick = 0:20:100;
ax.YLim = [0.45,numel(measureLabels)+0.55];
ax.YTick = 1:numel(measureLabels);
ax.YTickLabel = cellstr(measureLabels);
ax.YDir = 'reverse';
ax.XGrid = 'on';
ax.YGrid = 'on';
style_COMPASS_axes(ax,FontSize=Style.Font.Tick+0.5);
ax.FontWeight = 'bold';
ax.LineWidth = 1.25;
ax.XColor = Style.Neutral.Text;
ax.YColor = Style.Neutral.Text;
ax.GridColor = Style.Neutral.Axis;
ax.GridAlpha = 0.32;
ax.GridLineStyle = '-';
xlabel(ax,'Exact agreement among valid accepted pairs (%)', ...
    'FontWeight','bold');
end

function add_heading(fig,titleText,Style)
annotation(fig,'textbox',[0.035 0.925 0.93 0.055], ...
    'String',char(titleText),'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.FigureTitle,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

function rows = select_measure_rows(source,measureOrder,selection)
rows = source(selection,:);
[found,index] = ismember(measureOrder,string(rows.Measure));
if ~all(found) || height(rows) ~= numel(measureOrder)
    error('COMPASS:InvalidAgreementFigureGroup', ...
        'Expected exactly one row for every agreement measure.');
end
rows = rows(index,:);
end

function value = unique_scalar(values,label)
values = unique(double(values));
if numel(values) ~= 1
    error('COMPASS:InvalidAgreementFigureGroup', ...
        '%s is not a unique scalar.',label);
end
value = values;
end

function color = dataset_color(name,Style)
index = find(Style.Dataset.Names==name,1);
if isempty(index), error('Unknown dataset color: %s',name); end
color = Style.Dataset.Colors(index,:);
end

function color = dataset_pair_color(name,Style)
index = find(Style.DatasetPair.Names==name,1);
if isempty(index), error('Unknown dataset-pair color: %s',name); end
color = Style.DatasetPair.Colors(index,:);
end

function color = algorithm_color(name,Style)
index = find(Style.Algorithm.Names==name,1);
if isempty(index), error('Unknown algorithm color: %s',name); end
color = Style.Algorithm.Colors(index,:);
end

function output = darken(color,factor)
output = max(0,min(1,double(color)*factor));
end
