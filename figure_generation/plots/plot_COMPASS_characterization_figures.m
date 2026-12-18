function Figures = plot_COMPASS_characterization_figures(Data,options)
%PLOT_COMPASS_CHARACTERIZATION_FIGURES Create three independent charts.
% The three outputs mirror the chart groups in the reference slides and do
% not add manuscript subplot letters. LaTeX controls their final assembly.

arguments
    Data struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
Figures = struct();

Figures.Priority = figure('Visible',char(options.Visible),'Color',[1 1 1]);
style_COMPASS_figure(Figures.Priority,WidthInches=12.8,HeightInches=5.4);
ax = axes(Figures.Priority,'Position',[0.15 0.14 0.81 0.62]);
Plot = plot_COMPASS_stacked_distribution(ax,Data.PriorityCounts, ...
    Data.PriorityLabels,Style.Priority.Colors,Data.RunLabels, ...
    Orientation="horizontal",Title="", ...
    ValueFontSize=14,TickFontSize=16);
add_figure_title(Figures.Priority,"Priority class distribution", ...
    [0.15 0.91 0.81 0.06],20,Style);
position_legend(Plot.Legend,[0.15 0.80 0.81 0.06],15);

Figures.Pillars = figure('Visible',char(options.Visible),'Color',[1 1 1]);
style_COMPASS_figure(Figures.Pillars,WidthInches=12.8,HeightInches=5.4);
tierMatrices = {Data.TissueTierCounts,Data.SpatialTierCounts, ...
    Data.TemporalTierCounts};
tierTitles = ["Tissue tier distribution","Spatial tier distribution", ...
    "Temporal tier distribution"];
xStarts = [0.050 0.370 0.690];
axesWidth = 0.270;
for k = 1:3
    ax = axes(Figures.Pillars,'Position',[xStarts(k) 0.28 axesWidth 0.52]);
    Plot = plot_COMPASS_stacked_distribution(ax,tierMatrices{k}, ...
        Data.TierLabels,Style.Tier.Colors,Data.RunLabels, ...
        Orientation="vertical",Title="",ShowLegend=(k == 1), ...
        ValueFontSize=14,TickFontSize=14,XTickLabelRotation=45);
    add_figure_title(Figures.Pillars,tierTitles(k), ...
        [xStarts(k) 0.83 axesWidth 0.06],18,Style);
    position_legend(Plot.Legend,[0.05 0.91 0.91 0.06],15);
end

Figures.Anatomy = figure('Visible',char(options.Visible),'Color',[1 1 1]);
style_COMPASS_figure(Figures.Anatomy,WidthInches=12.8,HeightInches=5.4);
ax = axes(Figures.Anatomy,'Position',[0.15 0.14 0.81 0.62]);
Plot = plot_COMPASS_stacked_distribution(ax,Data.AnatomyCounts, ...
    Data.AnatomyLabels,Style.Anatomy.Colors,Data.RunLabels, ...
    Orientation="horizontal",Title="", ...
    ValueFontSize=14,TickFontSize=16);
add_figure_title(Figures.Anatomy,"Dominant anatomical region", ...
    [0.15 0.91 0.81 0.06],20,Style);
position_legend(Plot.Legend,[0.15 0.80 0.81 0.06],15);
end

function add_figure_title(fig,titleText,position,fontSize,Style)
annotation(fig,'textbox',position,'String',char(titleText), ...
    'FontName',char(Style.Font.Name),'FontSize',fontSize, ...
    'FontWeight','bold','Color',Style.Neutral.Text, ...
    'HorizontalAlignment','left','VerticalAlignment','middle', ...
    'EdgeColor','none','Margin',0);
end

function position_legend(legendHandle,band,fontSize)
if isempty(legendHandle)
    return;
end
legendHandle.Units = 'normalized';
legendHandle.FontSize = fontSize;
if isprop(legendHandle,'ItemTokenSize')
    legendHandle.ItemTokenSize = [18 11];
end
position = legendHandle.Position;
position(1) = band(1) + (band(3)-position(3))/2;
position(2) = band(2) + (band(4)-position(4))/2;
legendHandle.Position = position;
end
