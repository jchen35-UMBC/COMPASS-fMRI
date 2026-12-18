function fig = plot_COMPASS_ablation_sensitivity_figure(Data,options)
%PLOT_COMPASS_ABLATION_SENSITIVITY_FIGURE Annotated sensitivity matrix.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
fig = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','Priority-class sensitivity to prespecified changes');
style_COMPASS_figure(fig,WidthInches=Style.Figure.FullWidthInches, ...
    HeightInches=6.55);

annotation(fig,'textbox',[0.03 0.945 0.94 0.04], ...
    'String','Priority-class sensitivity to prespecified configuration changes', ...
    'EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',Style.Font.FigureTitle,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);

ax = axes(fig,'Position',[0.305 0.080 0.625 0.795]);
values = Data.ChangedClassCounts;
imageHandle = imagesc(ax,values,[0 max(22,Data.MaximumChangedClassCount)]);
imageHandle.AlphaData = isfinite(values);
hold(ax,'on');

map = parula(256);
% Reserve only the exact zero end of the scale for white. Using a wider
% white band can make a one-component change indistinguishable from zero.
map = [ones(2,3);map(1:254,:)];
colormap(ax,map);

nRows = size(values,1);
nColumns = size(values,2);
for x = 0.5:1:(nColumns+0.5)
    plot(ax,[x x],[0.5 nRows+0.5],'-','Color',[0.80 0.83 0.86], ...
        'LineWidth',0.90,'HandleVisibility','off');
end
for y = 0.5:1:(nRows+0.5)
    width = 0.90;
    color = [0.80 0.83 0.86];
    if any(abs(y-[10.5 12.5]) < 1e-12)
        width = 1.5;
        color = Style.Neutral.Axis;
    end
    plot(ax,[0.5 nColumns+0.5],[y y],'-','Color',color, ...
        'LineWidth',width,'HandleVisibility','off');
end
for x = [2.5 4.5]
    plot(ax,[x x],[-1.35 nRows+0.5],'-', ...
        'Color',Style.Neutral.Axis,'LineWidth',1.50, ...
        'HandleVisibility','off');
end

for r = 1:nRows
    for c = 1:nColumns
        value = values(r,c);
        textColor = contrasting_text_color(ax,value,Style);
        text(ax,c,r-0.13,sprintf('%d',value), ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontName',char(Style.Font.Name), ...
            'FontSize',Style.Font.Annotation,'FontWeight','bold', ...
            'Color',textColor);
        if value > 0
            transition = replace(Data.TopTransitions(r,c),"->"," to ");
            transitionLabel = sprintf('%s: %d', ...
                transition,Data.TopTransitionCounts(r,c));
            text(ax,c,r+0.19,transitionLabel, ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontName',char(Style.Font.Name), ...
                'FontSize',8.0,'FontWeight','bold', ...
                'Color',textColor);
        end
    end
end

datasetColors = [Style.Dataset.BSNIP2;Style.Dataset.GSP;Style.Dataset.HCP];
datasetNames = ["BSNIP2","GSP","HCP"];
for d = 1:3
    firstColumn = (d-1)*2+1;
    midpoint = firstColumn+0.5;
    text(ax,midpoint,-1.03,datasetNames(d), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.PanelTitle,'FontWeight','bold', ...
        'Color',datasetColors(d,:));
    text(ax,firstColumn,-0.42,'ERBM', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.Annotation,'FontWeight','bold', ...
        'Color',Style.Algorithm.ERBM);
    text(ax,firstColumn+1,-0.42,'Infomax', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.Annotation,'FontWeight','bold', ...
        'Color',Style.Algorithm.InfoMax);
end

hold(ax,'off');
ax.XLim = [0.5 nColumns+0.5];
ax.YLim = [-1.35 nRows+0.5];
ax.YDir = 'reverse';
ax.XTick = [];
ax.YTick = 1:nRows;
ax.YTickLabel = cellstr(Data.VariantLabels);
ax.TickLength = [0 0];
style_COMPASS_axes(ax,Grid=false,FontSize=8.2);
ax.Box = 'on';
ax.FontWeight = 'bold';
ax.LineWidth = 1.25;
ax.XColor = Style.Neutral.Text;
ax.YColor = Style.Neutral.Text;

cb = colorbar(ax,'eastoutside');
cb.Limits = [0 max(22,Data.MaximumChangedClassCount)];
cb.Ticks = [0 5 10 15 20];
cb.FontName = char(Style.Font.Name);
cb.FontSize = Style.Font.Tick+0.5;
cb.FontWeight = 'bold';
cb.Color = Style.Neutral.Text;
cb.LineWidth = 1.25;
cb.Label.String = 'Components changing priority class (of 100)';
cb.Label.FontName = char(Style.Font.Name);
cb.Label.FontSize = Style.Font.AxisLabel;
cb.Label.FontWeight = 'bold';
cb.Label.Color = Style.Neutral.Text;
end

function color = contrasting_text_color(ax,value,Style)
limits = clim(ax);
map = colormap(ax);
scaled = (value-limits(1))/max(eps,limits(2)-limits(1));
index = 1+round(max(0,min(1,scaled))*(size(map,1)-1));
background = map(index,:);
luminance = dot(background,[0.2126 0.7152 0.0722]);
if luminance < 0.48
    color = [1 1 1];
else
    color = Style.Neutral.Text;
end
end
