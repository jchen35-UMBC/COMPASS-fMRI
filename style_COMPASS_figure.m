function style_COMPASS_figure(fig, options)
%STYLE_COMPASS_FIGURE Apply canonical typography and physical dimensions.

arguments
    fig
    options.WidthInches (1,1) double = NaN
    options.HeightInches (1,1) double = NaN
end

Style = make_COMPASS_figure_style();
set(fig,'Color',Style.Figure.Background,'InvertHardcopy','off');

if isfinite(options.WidthInches) && isfinite(options.HeightInches)
    previousUnits = fig.Units;
    fig.Units = 'inches';
    position = fig.Position;
    position(3:4) = [options.WidthInches options.HeightInches];
    fig.Position = position;
    fig.PaperPositionMode = 'auto';
    fig.Units = previousUnits;
end

axesObjects = findall(fig,'Type','axes');
for k = 1:numel(axesObjects)
    if ~isappdata(axesObjects(k),'COMPASSCanonicalStyleApplied')
        style_COMPASS_axes(axesObjects(k));
    end
end

legends = findall(fig,'Type','legend');
for k = 1:numel(legends)
    if ~isappdata(legends(k),'COMPASSCanonicalStyleApplied')
        set(legends(k), ...
            'FontName',char(Style.Font.Name), ...
            'FontSize',Style.Font.Legend, ...
            'TextColor',Style.Neutral.Text, ...
            'Box','off');
    end
end

textObjects = findall(fig,'Type','text');
for k = 1:numel(textObjects)
    textObjects(k).FontName = char(Style.Font.Name);
end
end
