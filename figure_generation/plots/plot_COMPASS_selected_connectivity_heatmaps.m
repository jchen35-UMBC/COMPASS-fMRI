function Figures = plot_COMPASS_selected_connectivity_heatmaps(Data,options)
%PLOT_COMPASS_SELECTED_CONNECTIVITY_HEATMAPS Plot full-cohort or subset FNC.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

if isfield(Data,'Groups') && ~isempty(Data.Groups)
    groupCount = numel(Data.Groups);
    paired = groupCount == 2;
    Figures.SubjectFNCGroups = gobjects(1,groupCount);
    for groupIndex = 1:groupCount
        group = Data.Groups(groupIndex);
        titleText = sprintf('%s (n = %d)',group.Label,group.Subjects);
        if ~paired
            titleText = ['BSNIP2 Group-Mean Temporal FNC: ' titleText];
        end
        Figures.SubjectFNCGroups(groupIndex) = plot_heatmap( ...
            group.GroupMeanFNCR,Data.Order,titleText,options.Visible, ...
            paired,~paired || groupIndex == groupCount);
    end
else
    Figures.SubjectFNC = plot_heatmap(Data.GroupMeanFNCR,Data.Order, ...
        'BSNIP2 Group-Mean Temporal FNC by Functional Domain', ...
        options.Visible,false,true);
end
end

function figureHandle = plot_heatmap(matrix,Order,titleText,visible,paired,showScale)
Style = make_COMPASS_figure_style();
componentCount = size(matrix,1);
assert(isequal(size(matrix),[height(Order) height(Order)]), ...
    'COMPASS:PaperFigures:SelectedConnectivityPlotDimensions', ...
    'Heatmap and component-order dimensions differ.');
matrix(1:componentCount+1:end) = 0;

figureHandle = figure('Visible',char(visible), ...
    'Color',[1 1 1],'Name','Group-mean static FNC');
style_COMPASS_figure(figureHandle, ...
    WidthInches=Style.Figure.FullWidthInches,HeightInches=6.55);
titlePosition = [0.04 0.855 0.75 0.04];
axesPosition = [0.11 0.17 0.70 0.70];
titleSize = Style.Font.AxisLabel;
if paired
    titlePosition = [0.11 0.922 0.735 0.06];
    axesPosition = [0.11 0.105 0.735 0.786];
    titleSize = 18;
    % Equal canvas sizes align the two PNGs in the manuscript. The scale
    % drawn on the right applies to both panels.
    setappdata(figureHandle,'COMPASSExportPadding','figure');
end
annotation(figureHandle,'textbox',titlePosition, ...
    'String',titleText,'Interpreter','none', ...
    'EdgeColor','none','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
    'FontSize',titleSize,'FontWeight','bold','Color',[0 0 0]);

ax = axes(figureHandle,'Position',axesPosition);
imagesc(ax,matrix);
axis(ax,'image');
ax.XLim = [0.5 componentCount+0.5];
ax.YLim = [0.5 componentCount+0.5];
ax.YDir = 'reverse';
clim(ax,[-1 1]);
colormap(ax,compass_signed_fnc_colormap(257));
hold(ax,'on');
style_COMPASS_axes(ax,Grid=false,FontSize=5.8);

sourceLabels = cellstr(string(Order.SourceIC));
ax.XTick = 1:componentCount;
ax.YTick = 1:componentCount;
ax.XTickLabel = sourceLabels;
ax.YTickLabel = sourceLabels;
ax.XTickLabelRotation = 90;
ax.TickLength = [0 0];
ax.FontWeight = 'bold';
ax.XColor = [0 0 0];
ax.YColor = [0 0 0];
ax.LineWidth = 1.15;
ax.Box = 'on';
ax.Layer = 'top';

[centers,boundaries,domainShortNames] = domain_geometry(Order);
for boundary = boundaries(:)'
    xline(ax,boundary,'Color',[0 0 0],'LineWidth',1.25, ...
        'HandleVisibility','off');
    yline(ax,boundary,'Color',[0 0 0],'LineWidth',1.25, ...
        'HandleVisibility','off');
end
if paired
    ax.XTick = [];
    ax.YTick = centers;
    ax.YTickLabel = cellstr(domainShortNames);
    ax.FontSize = 15;
    % The narrow auditory block leaves too little room beside its neighbor.
    % Stagger any adjacent labels whose domain centers are close.
    for domainIndex = 1:numel(domainShortNames)
        bottomLabelY = componentCount + 1.3;
        if domainIndex > 1 && centers(domainIndex)-centers(domainIndex-1) < 3.2
            bottomLabelY = bottomLabelY + 2.2;
        end
        text(ax,centers(domainIndex),bottomLabelY,domainShortNames(domainIndex), ...
            'HorizontalAlignment','center','VerticalAlignment','top', ...
            'Clipping','off','FontSize',15,'FontWeight','bold','Color',[0 0 0]);
    end
else
    for domainIndex = 1:numel(domainShortNames)
        text(ax,-3.6,centers(domainIndex),char(domainShortNames(domainIndex)), ...
            'HorizontalAlignment','right','VerticalAlignment','middle', ...
            'Clipping','off','FontName',char(Style.Font.Name), ...
            'FontSize',7.5,'FontWeight','bold','Color',[0 0 0]);
        text(ax,centers(domainIndex),componentCount+4.6, ...
            char(domainShortNames(domainIndex)), ...
            'HorizontalAlignment','center','VerticalAlignment','top', ...
            'Clipping','off','FontName',char(Style.Font.Name), ...
            'FontSize',7.5,'FontWeight','bold','Color',[0 0 0]);
    end
end

if showScale
    colorbarHandle = colorbar(ax,'eastoutside');
    colorbarHandle.FontName = char(Style.Font.Name);
    colorbarHandle.FontSize = 8;
    colorbarHandle.FontWeight = 'bold';
    colorbarHandle.Color = [0 0 0];
    colorbarHandle.LineWidth = 1.0;
    colorbarHandle.Label.String = 'Group-mean static FNC (r)';
    colorbarHandle.Label.FontName = char(Style.Font.Name);
    colorbarHandle.Label.FontSize = Style.Font.AxisLabel;
    colorbarHandle.Label.FontWeight = 'bold';
    colorbarHandle.Label.Color = [0 0 0];
    if paired
        colorbarHandle.Position = [0.865 0.112 0.025 0.77];
        colorbarHandle.Ticks = [-1 -0.5 0 0.5 1];
        colorbarHandle.FontSize = 13;
        colorbarHandle.Label.String = 'Pearson r';
        colorbarHandle.Label.FontSize = 14;
        ax.Position = axesPosition;
    end
end
hold(ax,'off');
end

function [centers,boundaries,shortNames] = domain_geometry(Order)
names = unique(Order.PrimaryDomain,'stable');
centers = nan(numel(names),1);
ends = nan(numel(names),1);
shortNames = strings(numel(names),1);
for domainIndex = 1:numel(names)
    locations = find(Order.PrimaryDomain == names(domainIndex));
    assert(~isempty(locations), ...
        'COMPASS:PaperFigures:SelectedConnectivityEmptyDomain', ...
        'No components were found for domain %s.',names(domainIndex));
    centers(domainIndex) = mean(locations);
    ends(domainIndex) = max(locations);
    abbreviations = unique(string(Order.DomainShort(locations)),'stable');
    assert(isscalar(abbreviations), ...
        'COMPASS:PaperFigures:SelectedConnectivityDomainAbbreviation', ...
        'Domain %s has inconsistent abbreviations.',names(domainIndex));
    shortNames(domainIndex) = abbreviations;
end
boundaries = ends(1:end-1)+0.5;
end

function map = compass_signed_fnc_colormap(n)
anchorValues = [-1 -0.60 -0.25 -0.07 0 0.07 0.25 0.60 1];
anchorColors = [ ...
    0.00 0.10 0.78; 0.00 0.48 1.00; 0.00 0.84 0.48; ...
    0.68 1.00 0.76; 1.00 1.00 1.00; 1.00 1.00 0.62; ...
    1.00 0.86 0.00; 1.00 0.42 0.00; 0.95 0.00 0.00];
anchorX = (anchorValues+1)/2;
x = linspace(0,1,n)';
map = [interp1(anchorX,anchorColors(:,1),x,'linear'), ...
       interp1(anchorX,anchorColors(:,2),x,'linear'), ...
       interp1(anchorX,anchorColors(:,3),x,'linear')];
map = max(0,min(1,map));
end
