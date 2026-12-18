function Plot = plot_COMPASS_stacked_distribution( ...
    ax,counts,seriesLabels,colors,runLabels,options)
%PLOT_COMPASS_STACKED_DISTRIBUTION Draw a validated 100-component chart.

arguments
    ax
    counts double
    seriesLabels string
    colors double
    runLabels string
    options.Orientation (1,1) string {mustBeMember( ...
        options.Orientation,["horizontal","vertical"])} = "horizontal"
    options.Title (1,1) string = ""
    options.ShowLegend (1,1) logical = true
    options.ShowValues (1,1) logical = true
    options.ValueFontSize (1,1) double = 7.0
    options.TickFontSize (1,1) double = NaN
    options.XTickLabelRotation (1,1) double = 0
end

Style = make_COMPASS_figure_style();
if size(counts,1) ~= numel(runLabels)
    error('COMPASS:FigureDimensionMismatch', ...
        'One run label is required for every row of counts.');
end
if size(counts,2) ~= numel(seriesLabels) || ...
        size(colors,1) ~= numel(seriesLabels) || size(colors,2) ~= 3
    error('COMPASS:FigureDimensionMismatch', ...
        'Series labels, count columns, and colors must agree.');
end
if any(counts < 0,'all') || any(~isfinite(counts),'all')
    error('COMPASS:InvalidFigureCounts', ...
        'Stacked-chart counts must be finite and nonnegative.');
end
totals = sum(counts,2);
if any(totals <= 0)
    error('COMPASS:InvalidFigureCounts', ...
        'Every stacked-chart row must contain at least one observation.');
end

normalizedCounts = 100 .* counts ./ totals;
displayRunLabels = replace(runLabels,"InfoMax","Infomax");
hold(ax,'on');
if options.Orientation == "horizontal"
    bars = barh(ax,normalizedCounts,0.70,'stacked', ...
        'EdgeColor','none');
    ax.YTick = 1:numel(runLabels);
    ax.YTickLabel = cellstr(displayRunLabels);
    ax.YDir = 'normal';
    ax.XLim = [0 100];
    ax.XTick = 0:10:100;
    ax.XGrid = 'on';
    ax.YGrid = 'off';
    for k = 1:(numel(runLabels)-1)
        yline(ax,k+0.5,'Color',Style.Neutral.Grid, ...
            'LineWidth',0.6,'HandleVisibility','off');
    end
else
    bars = bar(ax,normalizedCounts,0.82,'stacked', ...
        'EdgeColor','none');
    ax.XTick = 1:numel(runLabels);
    ax.XTickLabel = cellstr(displayRunLabels);
    ax.YLim = [0 124];
    ax.YTick = 0:20:100;
    ax.YGrid = 'on';
    ax.XGrid = 'off';
    ax.XTickLabelRotation = options.XTickLabelRotation;
end

for j = 1:numel(bars)
    bars(j).FaceColor = colors(j,:);
end

if options.ShowValues
    % Choose the higher-contrast text color for each class or tier fill.
    linearColors = colors / 12.92;
    nonlinearChannels = colors > 0.04045;
    linearColors(nonlinearChannels) = ...
        ((colors(nonlinearChannels) + 0.055) / 1.055).^2.4;
    luminance = linearColors * [0.2126; 0.7152; 0.0722];
    labelColors = repmat(double(luminance < 0.179),1,3);
    cumulative = cumsum(normalizedCounts,2);
    for i = 1:size(counts,1)
        calloutIndex = 0;
        for j = 1:size(counts,2)
            if counts(i,j) <= 0
                continue;
            end
            center = cumulative(i,j) - normalizedCounts(i,j)/2;
            labelSize = options.ValueFontSize;
            labelBackground = 'none';
            if options.Orientation == "horizontal"
                xValue = center;
                yValue = i;
                if normalizedCounts(i,j) < 2
                    labelSize = min(labelSize,11);
                end
            else
                xValue = i;
                yValue = center;
                % Give thin segments room for legible, color-matched counts.
                if normalizedCounts(i,j) < 6
                    yValue = 104 + 7*calloutIndex;
                    labelSize = 11;
                    labelBackground = colors(j,:);
                    calloutIndex = calloutIndex + 1;
                end
            end
            text(ax,xValue,yValue,string(counts(i,j)), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontName',char(Style.Font.Name), ...
                'FontSize',labelSize, ...
                'FontWeight','bold', ...
                'Color',labelColors(j,:), ...
                'BackgroundColor',labelBackground, ...
                'Margin',0.5, ...
                'Clipping','on', ...
                'HandleVisibility','off');
        end
    end
end

style_COMPASS_axes(ax,Grid=false);
if isfinite(options.TickFontSize)
    ax.FontSize = options.TickFontSize;
end
ax.FontWeight = 'bold';
ax.LineWidth = 1.3;
ax.XColor = Style.Neutral.Text;
ax.YColor = Style.Neutral.Text;
ax.GridColor = Style.Neutral.Grid;
ax.GridAlpha = 1.0;

title(ax,options.Title,'FontName',char(Style.Font.Name), ...
    'FontWeight','bold','Color',Style.Neutral.Text);

legendHandle = gobjects(0);
if options.ShowLegend
    legendHandle = legend(ax,bars,cellstr(seriesLabels), ...
        'Location','northoutside','Orientation','horizontal', ...
        'NumColumns',numel(seriesLabels),'Box','off');
    legendHandle.FontName = char(Style.Font.Name);
    legendHandle.FontWeight = 'bold';
    legendHandle.TextColor = Style.Neutral.Text;
    setappdata(legendHandle,'COMPASSCanonicalStyleApplied',true);
end
hold(ax,'off');

Plot = struct('Axes',ax,'Bars',bars,'Legend',legendHandle);
end
