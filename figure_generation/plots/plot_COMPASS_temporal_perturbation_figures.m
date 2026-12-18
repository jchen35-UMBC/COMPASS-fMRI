function Figures = plot_COMPASS_temporal_perturbation_figures(Data,options)
%PLOT_COMPASS_TEMPORAL_PERTURBATION_FIGURES Plot IC13 Tiers 1--4.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
% The central style stores priority colors as an ordered palette rather
% than fields named A--E. Use the approved manuscript tier colors directly
% here: Tier 1 green, Tier 2 blue, Tier 3 orange, and Tier 4 red.
tierColors = [0.0000 0.6000 0.3000; ...
              0.0000 0.4470 0.7410; ...
              0.9290 0.6940 0.1250; ...
              0.8390 0.1530 0.1570];
% Keep the outlier markers amber and use a darker Tier 3 title for contrast.
lineColor = [0 0 0];
markerColor = tierColors(3,:);
tierColors(3,:) = [0.65 0.31 0.00];

maximumAbsoluteValue = max(abs(Data.StandardizedTimecourses(:)),[], ...
    'omitnan');
sharedLimit = max(4,ceil(maximumAbsoluteValue));
% Leave a small visual margin so the largest markers are not clipped by
% the shared axis limits.
sharedYLimits = [-sharedLimit-0.5 sharedLimit+0.5];
sharedXLimits = [min(Data.TimePoint) max(Data.TimePoint)];

Figures = gobjects(1,numel(Data.TargetDoses)+1);
for q = 1:numel(Data.TargetDoses)
    fig = figure('Visible',char(options.Visible), ...
        'Color',Style.Figure.Background, ...
        'Name',sprintf('IC13 temporal perturbation Tier %d', ...
        Data.TemporalTiers(q)));
    style_COMPASS_figure(fig,WidthInches=3.35,HeightInches=2.65);
    ax = axes(fig,'Position',[0.20 0.23 0.73 0.64]);
    draw_timecourse(ax,Data,q,Style,lineColor,markerColor, ...
        tierColors(Data.TemporalTiers(q),:),sharedXLimits,sharedYLimits, ...
        true,true,"individual");
    Figures(q) = fig;
end

rowFigure = figure('Visible',char(options.Visible), ...
    'Color',Style.Figure.Background, ...
    'Name','IC13 temporal additive-outlier tier sequence');
style_COMPASS_figure(rowFigure, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=5.10);
layout = tiledlayout(rowFigure,2,2, ...
    'TileSpacing','compact','Padding','compact');
for q = 1:numel(Data.TargetDoses)
    ax = nexttile(layout,q);
    draw_timecourse(ax,Data,q,Style,lineColor,markerColor, ...
        tierColors(Data.TemporalTiers(q),:),sharedXLimits,sharedYLimits, ...
        false,false,"composite");
    if mod(q,2) == 0
        ax.YTickLabel = [];
    end
end
xlabel(layout,'Time point','FontName',char(Style.Font.Name), ...
    'FontSize',12,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
ylabel(layout,'Standardized component amplitude', ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',12,'FontWeight','bold', ...
    'Color',Style.Neutral.Text);
Figures(end) = rowFigure;
end

function draw_timecourse(ax,Data,index,Style,lineColor,markerColor, ...
        tierColor,xLimits,yLimits,showXAxisLabel,showYAxisLabel,panelType)
if panelType == "individual"
    tickFontSize = 13;
    xLabelFontSize = 14.5;
    yLabelFontSize = 12.2;
    titleFontSize = 14.5;
    yAxisLabel = 'Standardized amplitude';
else
    tickFontSize = 10.5;
    xLabelFontSize = 12;
    yLabelFontSize = 12;
    titleFontSize = 11.5;
    yAxisLabel = 'Standardized component amplitude';
end
trace = Data.StandardizedTimecourses(:,index);
plot(ax,Data.TimePoint,trace,'-','Color',lineColor, ...
    'LineWidth',max(2.3,Style.Line.AxisWidth));
hold(ax,'on');
yline(ax,0,':','Color',Style.Neutral.Grid, ...
    'LineWidth',Style.Line.AxisWidth,'HandleVisibility','off');
scatter(ax,Data.TimePoint(Data.OutlierLocations), ...
    trace(Data.OutlierLocations),38,markerColor,'filled', ...
    'MarkerEdgeColor','white','LineWidth',0.90);
hold(ax,'off');

ax.XLim = xLimits;
ax.YLim = yLimits;
ax.XGrid = 'on';
ax.YGrid = 'on';
ax.GridColor = Style.Neutral.Axis;
ax.GridAlpha = 0.42;
ax.MinorGridAlpha = 0.18;
style_COMPASS_axes(ax,Grid=false,FontSize=tickFontSize);
ax.XGrid = 'on';
ax.YGrid = 'on';
ax.GridColor = Style.Neutral.Axis;
ax.GridAlpha = 0.42;
ax.Box = 'off';
ax.FontWeight = 'bold';
ax.LineWidth = 1.60;
ax.XColor = Style.Neutral.Text;
ax.YColor = Style.Neutral.Text;

doseLabel = sprintf('%g SD',Data.TargetDoses(index));
title(ax,sprintf('%s | Tier %d | Class %s',doseLabel, ...
    Data.TemporalTiers(index),Data.PriorityClasses(index)), ...
    'FontName',char(Style.Font.Name), ...
    'FontSize',titleFontSize,'FontWeight','bold', ...
    'Color',tierColor);
if showXAxisLabel
    xlabel(ax,'Time point','FontName',char(Style.Font.Name), ...
        'FontSize',xLabelFontSize,'FontWeight','bold');
else
    xlabel(ax,'');
end
if showYAxisLabel
    ylabel(ax,yAxisLabel, ...
        'FontName',char(Style.Font.Name), ...
        'FontSize',yLabelFontSize,'FontWeight','bold');
end
end
