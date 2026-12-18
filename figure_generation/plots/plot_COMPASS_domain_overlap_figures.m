function Figures = plot_COMPASS_domain_overlap_figures(Data,options)
%PLOT_COMPASS_DOMAIN_OVERLAP_FIGURES Plot unpooled contextual agreement.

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
    'Name','Within-dataset contextual functional-domain agreement');
style_COMPASS_figure(fig, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=3.65);
add_heading(fig,"Within-dataset contextual functional-domain agreement",Style);

ax = axes(fig,'Position',[0.18 0.26 0.77 0.59]);
rows = cell(numel(Data.WithinDatasetOrder),1);
colors = zeros(numel(Data.WithinDatasetOrder),3);
for d = 1:numel(Data.WithinDatasetOrder)
    dataset = Data.WithinDatasetOrder(d);
    row = Data.Comparisons(Data.Comparisons.Scope=="Within dataset" & ...
        Data.Comparisons.Dataset==dataset,:);
    assert_single_row(row,dataset);
    rows{d} = row;
    colors(d,:) = dataset_color(dataset,Style);
end
rows = vertcat(rows{:});
add_domain_overlap_points(ax,rows,colors,Style);
finish_domain_axes(ax,Data.WithinDatasetOrder,Style);
add_metric_legend(ax,Style);
end

function fig = make_across_dataset_figure(Data,Style,options)
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Across-dataset contextual functional-domain agreement');
style_COMPASS_figure(fig, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=3.65);
add_heading(fig,"Across-dataset contextual functional-domain agreement",Style);

positions = [0.16 0.28 0.33 0.57; 0.61 0.28 0.33 0.57];
firstAxes = gobjects(0);
for a = 1:numel(Data.AlgorithmOrder)
    algorithm = Data.AlgorithmOrder(a);
    rows = cell(numel(Data.AcrossDatasetPairOrder),1);
    colors = zeros(numel(Data.AcrossDatasetPairOrder),3);
    for p = 1:numel(Data.AcrossDatasetPairOrder)
        pair = Data.AcrossDatasetPairOrder(p);
        row = Data.Comparisons(Data.Comparisons.Scope=="Across datasets" & ...
            Data.Comparisons.DatasetPair==pair & ...
            Data.Comparisons.Algorithm==algorithm,:);
        assert_single_row(row,pair+" "+algorithm);
        rows{p} = row;
        colors(p,:) = dataset_pair_color(pair,Style);
    end
    rows = vertcat(rows{:});
    ax = axes(fig,'Position',positions(a,:));
    add_domain_overlap_points(ax,rows,colors,Style);
    finish_domain_axes(ax,Data.AcrossDatasetPairOrder,Style);
    xlabel(ax,'');
    title(ax,char(replace(algorithm,"InfoMax","Infomax")), ...
        'Color',algorithm_color(algorithm,Style), ...
        'FontWeight','bold','FontSize',Style.Font.PanelTitle+1);
    if a == 2
        ax.YTickLabel = [];
    else
        firstAxes = ax;
    end
end
add_metric_legend(firstAxes,Style,[0.265 0.025 0.47 0.045]);
annotation(fig,'textbox',[0.20 0.115 0.60 0.05], ...
    'String','Percentage of the stated denominator (%)', ...
    'EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.AxisLabel,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

function add_domain_overlap_points(ax,rows,colors,Style)
hold(ax,'on');
y = (1:height(rows))';
for k = 1:height(rows)
    color = colors(k,:);
    bothX = rows.BothDomainAssignedPercent(k);
    sharedX = rows.SharedGivenBothAssignedPercent(k);
    scatter(ax,bothX,y(k)-0.10,62,color,'s','filled', ...
        'MarkerEdgeColor',darken(color,0.68),'LineWidth',1.0, ...
        'HandleVisibility','off');
    scatter(ax,sharedX,y(k)+0.10,66,color,'o','filled', ...
        'MarkerEdgeColor',darken(color,0.68),'LineWidth',1.0, ...
        'HandleVisibility','off');
    bothLabel = sprintf('%.1f%% (%d/%d)',bothX, ...
        rows.BothDomainAssignedCount(k),rows.AcceptedPairs(k));
    sharedLabel = sprintf('%.1f%% (%d/%d)',sharedX, ...
        rows.SharedDomainCount(k),rows.BothDomainAssignedCount(k));
    add_value_label(ax,bothX,y(k)-0.10,bothLabel,color,Style);
    add_value_label(ax,sharedX,y(k)+0.10,sharedLabel,color,Style);
end
hold(ax,'off');
end

function add_value_label(ax,x,y,label,color,Style)
if x >= 84
    labelX = x-1.2;
    alignment = 'right';
else
    labelX = x+1.2;
    alignment = 'left';
end
text(ax,labelX,y,label,'HorizontalAlignment',alignment, ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.Annotation+0.5,'FontWeight','bold', ...
    'Color',darken(color,0.70),'Clipping','on');
end

function finish_domain_axes(ax,rowLabels,Style)
ax.XLim = [0 100];
ax.XTick = 0:20:100;
ax.YLim = [0.45,numel(rowLabels)+0.55];
ax.YTick = 1:numel(rowLabels);
ax.YTickLabel = cellstr(rowLabels);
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
xlabel(ax,'Percentage of the stated denominator (%)', ...
    'FontWeight','bold');
end

function add_metric_legend(ax,Style,position)
if nargin < 3, position = []; end
hold(ax,'on');
square = scatter(ax,nan,nan,54,Style.Neutral.Axis,'s','filled', ...
    'MarkerEdgeColor',darken(Style.Neutral.Axis,0.68), ...
    'DisplayName','Both assigned / accepted pairs');
circle = scatter(ax,nan,nan,58,Style.Neutral.Axis,'o','filled', ...
    'MarkerEdgeColor',darken(Style.Neutral.Axis,0.68), ...
    'DisplayName','Shared >=1 domain / both assigned');
hold(ax,'off');
lgd = legend(ax,[square circle],'Orientation','horizontal', ...
    'Location','southoutside','Box','off', ...
    'FontName',char(Style.Font.Name),'FontSize',Style.Font.Legend);
if ~isempty(position), lgd.Position = position; end
lgd.FontWeight = 'bold';
lgd.TextColor = Style.Neutral.Text;
end

function add_heading(fig,titleText,Style)
annotation(fig,'textbox',[0.035 0.925 0.93 0.055], ...
    'String',char(titleText),'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.FigureTitle,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

function assert_single_row(row,label)
if height(row) ~= 1
    error('COMPASS:InvalidDomainOverlapFigureGroup', ...
        '%s expected exactly one comparison row.',label);
end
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
