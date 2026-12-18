function style_COMPASS_axes(ax, options)
%STYLE_COMPASS_AXES Apply the canonical COMPASS axis style.

arguments
    ax
    options.Grid (1,1) logical = true
    options.FontSize (1,1) double = NaN
end

Style = make_COMPASS_figure_style();
fontSize = options.FontSize;
if isnan(fontSize)
    fontSize = Style.Font.Tick;
end

set(ax, ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',fontSize, ...
    'LineWidth',Style.Line.AxisWidth, ...
    'TickDir','out', ...
    'TickLength',[0.012 0.012], ...
    'Color',Style.Neutral.Background, ...
    'XColor',Style.Neutral.Axis, ...
    'YColor',Style.Neutral.Axis, ...
    'GridColor',Style.Neutral.Grid, ...
    'GridAlpha',Style.Line.GridAlpha, ...
    'MinorGridAlpha',Style.Line.GridAlpha/2, ...
    'Layer','top', ...
    'Box','off');

if options.Grid
    grid(ax,'on');
else
    grid(ax,'off');
end

ax.XLabel.FontName = char(Style.Font.Name);
ax.XLabel.FontSize = Style.Font.AxisLabel;
ax.XLabel.Color = Style.Neutral.Text;
ax.YLabel.FontName = char(Style.Font.Name);
ax.YLabel.FontSize = Style.Font.AxisLabel;
ax.YLabel.Color = Style.Neutral.Text;
ax.Title.FontName = char(Style.Font.Name);
ax.Title.FontSize = Style.Font.PanelTitle;
ax.Title.FontWeight = 'normal';
ax.Title.Color = Style.Neutral.Text;
setappdata(ax,'COMPASSCanonicalStyleApplied',true);
end
