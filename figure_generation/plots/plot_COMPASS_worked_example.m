function figures = plot_COMPASS_worked_example(seconds,timeCourses,mapFiles,options)
%PLOT_COMPASS_WORKED_EXAMPLE Draw untitled map-and-trace panels for LaTeX.

arguments
    seconds (:,1) double
    timeCourses (:,2) double
    mapFiles (2,1) string
    options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "off"
end

Style = make_COMPASS_figure_style();
yLimit = max(4,2*ceil(max(abs(timeCourses),[],'all')/2));
timeLimit = 90 * ceil(seconds(end)/90);
mapRangeMax = [12.5 6.7]; % From the original IC42 and IC87 GIFT displays.
figures = gobjects(numel(mapFiles),1);

for k = 1:numel(mapFiles)
    fig = figure('Visible',char(options.Visible));
    figures(k) = fig;
    style_COMPASS_figure(fig,WidthInches=3.2,HeightInches=2.65);

    gift = imread(mapFiles(k));
    map = axes(fig,'Position',[0.035 0.585 0.930 0.398]);
    image(map,gift_triptych(gift));
    axis(map,'image','off');
    setappdata(map,'COMPASSCanonicalStyleApplied',true);

    % Reuse the exact color strip and preserve the per-map display range.
    key = axes(fig,'Position',[0.335 0.538 0.330 0.017]);
    image(key,gift(602:611,340:611,:));
    axis(key,'tight','off');
    setappdata(key,'COMPASSCanonicalStyleApplied',true);
    scale_label(fig,Style,[0.285 0.518 0.040 0.055],"2","right");
    scale_label(fig,Style,[0.675 0.518 0.100 0.055],string(mapRangeMax(k)),"left");

    trace = axes(fig,'Position',[0.200 0.152 0.731 0.317]);
    plot(trace,seconds,timeCourses(:,k),'Color',[0 0 0],'LineWidth',1.8);
    yline(trace,0,':','Color',Style.Neutral.Grid,'LineWidth',Style.Line.AxisWidth);
    style_COMPASS_axes(trace,FontSize=9);
    trace.XLim = [0 timeLimit];
    trace.XTick = 0:90:timeLimit;
    trace.YLim = [-yLimit yLimit];
    trace.YTick = -yLimit:2:yLimit;
    trace.FontWeight = 'bold';
    trace.LineWidth = 1.25;
    trace.GridColor = Style.Neutral.Axis;
    trace.GridAlpha = 0.32;
    trace.XColor = Style.Neutral.Text;
    trace.YColor = Style.Neutral.Text;
    xlabel(trace,'Time (s)','FontSize',9.5,'FontWeight','bold');
    ylabel(trace,{'Standardized','amplitude'},'FontSize',9.5,'FontWeight','bold');
end
end

function panel = gift_triptych(gift)
% Keep equal pixel magnification in all six views. The same fixed windows
% cover the visible brain slices in both exports and omit the GIFT header.
rows = 351:526;
columns = {130:305,405:549,661:805};
gap = zeros(numel(rows),9,size(gift,3),'like',gift);
panel = [gift(rows,columns{1},:) gap gift(rows,columns{2},:) ...
    gap gift(rows,columns{3},:)];
end

function scale_label(fig,Style,position,value,alignment)
annotation(fig,'textbox',position,'String',value, ...
    'FontName',char(Style.Font.Name),'FontSize',8,'Color',Style.Neutral.Text, ...
    'HorizontalAlignment',alignment,'VerticalAlignment','middle', ...
    'Interpreter','none','FitBoxToText','off','EdgeColor','none','Margin',0);
end
