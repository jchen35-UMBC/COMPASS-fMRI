function Figures = plot_COMPASS_domain_assignment_figures(Data,options)
%PLOT_COMPASS_DOMAIN_ASSIGNMENT_FIGURES Plot one paired chart per dataset.

arguments
    Data (1,1) struct
    options.Visible (1,1) string {mustBeMember( ...
        options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
Figures = struct();
for d = 1:numel(Data.DatasetOrder)
    dataset = Data.DatasetOrder(d);
    fig = figure('Visible',char(options.Visible), ...
        'Color',Style.Figure.Background,'Name',char(dataset + ...
        " expanded functional-domain assignments"));
    style_COMPASS_figure(fig, ...
        WidthInches=Style.Figure.FullWidthInches,HeightInches=4.35);

    annotation(fig,'textbox',[0.04 0.925 0.92 0.055], ...
        'String',char(dataset + ...
        " Allen-style domain membership by COMPASS priority class"), ...
        'EdgeColor','none','HorizontalAlignment','center', ...
        'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
        'FontSize',Style.Font.FigureTitle,'FontWeight','bold', ...
        'Color',Style.Neutral.Text);
    % Reserve enough room for long labels such as "Cognitive Control" on
    % both panels. These margins are intentionally fixed so the standalone
    % manuscript exports do not clip labels at Springer column widths.
    axesPositions = [0.160 0.205 0.310 0.58; ...
                     0.660 0.205 0.310 0.58];
    datasetRows = Data.Counts(string(Data.Counts.Dataset) == dataset,:);
    maxMemberships = max(datasetRows.TotalMemberships);
    xMaximum = max(5,5*ceil(maxMemberships/5));

    for a = 1:numel(Data.AlgorithmOrder)
        algorithm = Data.AlgorithmOrder(a);
        ax = axes(fig,'Position',axesPositions(a,:));
        rows = datasetRows(string(datasetRows.Algorithm) == algorithm,:);
        rows = order_domain_rows(rows,Data.DomainOrder,dataset,algorithm);
        values = [rows.A,rows.B,rows.C,rows.D];

        bars = barh(ax,1:numel(Data.DomainOrder),values,'stacked', ...
            'BarWidth',0.68,'EdgeColor','none');
        for p = 1:numel(bars)
            bars(p).FaceColor = Style.Priority.Colors(p,:);
        end
        hold(ax,'on');
        add_segment_labels(ax,values,Style);
        hold(ax,'off');

        ax.YTick = 1:numel(Data.DomainOrder);
        ax.YTickLabel = cellstr(Data.DomainOrder);
        ax.YLim = [0.5,numel(Data.DomainOrder)+0.5];
        ax.XLim = [0,xMaximum];
        ax.XTick = 0:5:xMaximum;
        ax.XGrid = 'on';
        ax.YGrid = 'on';
        ax.GridLineStyle = '-';
        style_COMPASS_axes(ax,FontSize=Style.Font.Tick+0.5);
        % These dense manuscript panels need stronger guides after they are
        % reduced and stacked in LaTeX. Keep the heavier treatment local to
        % this figure family rather than changing the shared COMPASS style.
        ax.FontWeight = 'bold';
        ax.LineWidth = 1.25;
        ax.XColor = Style.Neutral.Text;
        ax.YColor = Style.Neutral.Text;
        ax.GridColor = Style.Neutral.Axis;
        ax.GridAlpha = 0.32;
        title(ax,char(dataset + " " + replace(algorithm,"InfoMax","Infomax")), ...
            'FontWeight','bold','FontSize',Style.Font.PanelTitle+1);
        legendHandle = legend(ax,bars,cellstr(Data.PriorityLabels), ...
            'Location','northoutside','Orientation','horizontal', ...
            'NumColumns',4);
        legendHandle.FontWeight = 'bold';
        legendHandle.FontSize = Style.Font.Legend+0.5;
        legendHandle.TextColor = Style.Neutral.Text;

        summaryRow = Data.RunSummary( ...
            string(Data.RunSummary.Dataset) == dataset & ...
            string(Data.RunSummary.Algorithm) == algorithm,:);
        if height(summaryRow) ~= 1
            error('COMPASS:MissingDomainFigureRun', ...
                'Expected one summary row for %s %s.',dataset,algorithm);
        end
        summaryText = sprintf( ...
            '%d unique components, %d memberships, %d multi-domain', ...
            summaryRow.UniqueAssignedComponents, ...
            summaryRow.DomainMembershipRows, ...
            summaryRow.MultiDomainComponents);
        annotation(fig,'textbox',[axesPositions(a,1)-0.015 0.09 ...
            axesPositions(a,3)+0.03 0.05], ...
            'String',summaryText,'EdgeColor','none', ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontName',char(Style.Font.Name), ...
            'FontSize',Style.Font.Annotation,'FontWeight','bold', ...
            'Color',Style.Neutral.Axis);
    end
    Figures.(char(dataset)) = fig;
end
end

function rows = order_domain_rows(rows,domainOrder,dataset,algorithm)
if height(rows) ~= numel(domainOrder)
    error('COMPASS:IncompleteDomainFigureRows', ...
        'Expected %d domain rows for %s %s; found %d.', ...
        numel(domainOrder),dataset,algorithm,height(rows));
end
ordered = zeros(numel(domainOrder),1);
for k = 1:numel(domainOrder)
    match = find(string(rows.Domain) == domainOrder(k));
    if numel(match) ~= 1
        error('COMPASS:InvalidDomainFigureRows', ...
            'Expected one %s row for %s %s.', ...
            domainOrder(k),dataset,algorithm);
    end
    ordered(k) = match;
end
rows = rows(ordered,:);
end

function add_segment_labels(ax,values,Style)
cumulative = cumsum(values,2);
for row = 1:size(values,1)
    for column = 1:size(values,2)
        count = values(row,column);
        if count < 2
            continue
        end
        x = cumulative(row,column) - count/2;
        color = [1 1 1];
        if column == 3
            color = Style.Neutral.Text;
        end
        text(ax,x,row,string(count), ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontName',char(Style.Font.Name), ...
            'FontSize',Style.Font.Annotation,'FontWeight','bold', ...
            'Color',color,'Clipping','on');
    end
end
end
