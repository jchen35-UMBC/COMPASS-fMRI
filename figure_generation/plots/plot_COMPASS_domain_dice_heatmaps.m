function Figures = plot_COMPASS_domain_dice_heatmaps(Data,options)
%PLOT_COMPASS_DOMAIN_DICE_HEATMAPS Plot internal and NeuroMark Dice maps.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
Figures = struct();
Figures.Internal = make_internal_figure(Data,Style,options.Visible);
Figures.Neuromark = make_neuromark_figure(Data,Style,options.Visible);
end

function fig = make_internal_figure(Data,Style,visible)
matrix = [Data.Internal.DiceMatrix;Data.Internal.MedianDice];
rowLabels = [Data.DomainOrder;"Median"];
specs = Data.Internal.Specification;
columnColors = zeros(height(specs),3);
for k = 1:height(specs)
    columnColors(k,:) = categorical_color( ...
        specs.ColorRole(k),specs.ColorName(k),Style);
end
withinDatasetLabel = "Within dataset";
groups = table([1;4;7],[3;6;9], ...
    [withinDatasetLabel;"ERBM";"Infomax"], ...
    [Style.Neutral.Text;Style.Algorithm.ERBM;Style.Algorithm.InfoMax], ...
    'VariableNames',{'Start','Stop','Label','Color'});

fig = make_heatmap(matrix,rowLabels, ...
    replace(string(specs.DisplayLabel),"InfoMax","Infomax"), ...
    columnColors,groups, ...
    "Internal merged-domain Dice reproducibility", ...
    Style,visible);
end

function fig = make_neuromark_figure(Data,Style,visible)
matrix = [Data.Neuromark.DiceMatrix;Data.Neuromark.MedianDice];
rowLabels = [Data.DomainOrder;"Median"];
specs = Data.Neuromark.Specification;
columnColors = zeros(height(specs),3);
for k = 1:height(specs)
    columnColors(k,:) = algorithm_color(specs.Algorithm(k),Style);
end
groups = table([1;3;5],[2;4;6],["GSP";"BSNIP2";"HCP"], ...
    [Style.Dataset.GSP;Style.Dataset.BSNIP2;Style.Dataset.HCP], ...
    'VariableNames',{'Start','Stop','Label','Color'});

fig = make_heatmap(matrix,rowLabels, ...
    replace(string(specs.DisplayLabel),"InfoMax","Infomax"), ...
    columnColors,groups, ...
    "COMPASS-NeuroMark merged-domain Dice correspondence", ...
    Style,visible);
end

function fig = make_heatmap(values,rowLabels,columnLabels,columnColors, ...
        groups,titleText,Style,visible)
fig = figure('Visible',char(visible),'Color',Style.Figure.Background, ...
    'Name',char(titleText));
style_COMPASS_figure(fig,WidthInches=Style.Figure.FullWidthInches, ...
    HeightInches=4.10);
add_heading(fig,titleText,Style);

ax = axes(fig,'Position',[0.205 0.18 0.655 0.64]);
ax.Color = [0.93 0.94 0.95];
imageHandle = imagesc(ax,values,[0 1]);
imageHandle.AlphaData = isfinite(values);
colormap(ax,parula(256));
hold(ax,'on');

nRows = size(values,1);
nColumns = size(values,2);
gridColor = [0.80 0.83 0.86];
for x = 0.5:1:(nColumns+0.5)
    plot(ax,[x x],[0.5 nRows+0.5],'-','Color',gridColor, ...
        'LineWidth',0.90,'HandleVisibility','off');
end
for y = 0.5:1:(nRows+0.5)
    width = 0.65;
    color = gridColor;
    if abs(y-(nRows-0.5)) < 1e-12
        width = 1.60;
        color = Style.Neutral.Axis;
    end
    plot(ax,[0.5 nColumns+0.5],[y y],'-','Color',color, ...
        'LineWidth',width,'HandleVisibility','off');
end
add_cell_labels(ax,values,Style);
add_aligned_headers(ax,columnColors,groups,Style,nRows);
hold(ax,'off');

ax.XLim = [0.5 nColumns+0.5];
ax.YLim = [-0.85 nRows+0.5];
ax.YDir = 'reverse';
ax.XTick = 1:nColumns;
ax.XTickLabel = cellstr(columnLabels);
ax.YTick = 1:nRows;
ax.YTickLabel = cellstr(rowLabels);
ax.TickLength = [0 0];
style_COMPASS_axes(ax,Grid=false,FontSize=Style.Font.Tick+0.5);
ax.Box = 'on';
ax.FontWeight = 'bold';
ax.LineWidth = 1.25;
ax.XColor = Style.Neutral.Text;
ax.YColor = Style.Neutral.Text;
ax.XTickLabelRotation = 28;
ax.YLabel.String = 'Functional domain';
ax.YLabel.FontWeight = 'bold';

cb = colorbar(ax,'eastoutside');
cb.Limits = [0 1];
cb.Ticks = 0:0.2:1;
cb.FontName = char(Style.Font.Name);
cb.FontSize = Style.Font.Tick+0.5;
cb.FontWeight = 'bold';
cb.Color = Style.Neutral.Text;
cb.LineWidth = 1.25;
cb.Label.String = 'Dice coefficient (0-1)';
cb.Label.FontName = char(Style.Font.Name);
cb.Label.FontSize = Style.Font.AxisLabel;
cb.Label.FontWeight = 'bold';
cb.Label.Color = Style.Neutral.Text;

end

function add_cell_labels(ax,values,Style)
for r = 1:size(values,1)
    for c = 1:size(values,2)
        value = values(r,c);
        if isfinite(value)
            map = colormap(ax);
            limits = clim(ax);
            scaled = (value-limits(1))/max(eps,limits(2)-limits(1));
            index = 1+round(max(0,min(1,scaled))*(size(map,1)-1));
            background = map(index,:);
            luminance = dot(background,[0.2126 0.7152 0.0722]);
            if luminance < 0.52
                textColor = [1 1 1];
            else
                textColor = Style.Neutral.Text;
            end
            weight = 'bold';
            text(ax,c,r,sprintf('%.2f',value), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontName',char(Style.Font.Name), ...
                'FontSize',Style.Font.Annotation+0.5, ...
                'FontWeight',weight,'Color',textColor);
        else
            text(ax,c,r,'NA','HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontName',char(Style.Font.Name), ...
                'FontSize',Style.Font.Annotation+0.5, ...
                'Color',Style.Neutral.Reference);
        end
    end
end
end

function add_aligned_headers(ax,columnColors,groups,Style,nRows)
nColumns = size(columnColors,1);
for c = 1:nColumns
    rectangle(ax,'Position',[c-0.46 0.12 0.92 0.22], ...
        'FaceColor',columnColors(c,:),'EdgeColor','none');
end
for g = 1:height(groups)
    midpoint = mean([groups.Start(g),groups.Stop(g)]);
    text(ax,midpoint,-0.45,groups.Label(g), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.PanelTitle,'FontWeight','bold', ...
        'Color',groups.Color(g,:));
    if g < height(groups)
        boundary = groups.Stop(g)+0.5;
        plot(ax,[boundary boundary],[-0.80 nRows+0.5],'-', ...
            'Color',Style.Neutral.Axis,'LineWidth',1.1);
    end
end
end

function color = categorical_color(role,name,Style)
switch string(role)
    case "Dataset"
        index = find(Style.Dataset.Names==string(name),1);
        if isempty(index), error('Unknown dataset color: %s',name); end
        color = Style.Dataset.Colors(index,:);
    case "DatasetPair"
        index = find(Style.DatasetPair.Names==string(name),1);
        if isempty(index), error('Unknown dataset-pair color: %s',name); end
        color = Style.DatasetPair.Colors(index,:);
    case "Algorithm"
        color = algorithm_color(name,Style);
    otherwise
        error('Unknown categorical color role: %s',role);
end
end

function color = algorithm_color(name,Style)
index = find(Style.Algorithm.Names==string(name),1);
if isempty(index), error('Unknown algorithm color: %s',name); end
color = Style.Algorithm.Colors(index,:);
end

function add_heading(fig,titleText,Style)
annotation(fig,'textbox',[0.035 0.925 0.93 0.055], ...
    'String',char(titleText),'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.FigureTitle,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
end

