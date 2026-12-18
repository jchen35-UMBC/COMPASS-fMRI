function FigureFiles = export_COMPASS_figure(fig, saveDirectory, stem, options)
%EXPORT_COMPASS_FIGURE Save publication figures as 300-DPI PNG and PDF.

arguments
    fig
    saveDirectory (1,1) string
    stem (1,1) string
    options.PNGResolution (1,1) double = NaN
    options.SaveFIG (1,1) logical = false
end

Style = make_COMPASS_figure_style();
resolution = options.PNGResolution;
if isnan(resolution)
    resolution = Style.Export.PNGResolution;
end
if ~isfinite(resolution) || resolution <= 0
    error('COMPASS:InvalidExportResolution', ...
        'PNG resolution must be a positive finite value.');
end
if ~isfolder(saveDirectory)
    mkdir(saveDirectory);
end

style_COMPASS_figure(fig);
pngFile = fullfile(saveDirectory,stem + ".png");
pdfFile = fullfile(saveDirectory,stem + ".pdf");
graphicsOptions = {'BackgroundColor',Style.Figure.Background};
if isappdata(fig,'COMPASSExportPadding')
    graphicsOptions = [graphicsOptions {'Padding',getappdata(fig,'COMPASSExportPadding')}];
end
exportgraphics(fig,pngFile,'Resolution',resolution,graphicsOptions{:});
exportgraphics(fig,pdfFile,'ContentType',char(Style.Export.PDFContentType), ...
    graphicsOptions{:});

FigureFiles = [string(pngFile);string(pdfFile)];
if options.SaveFIG
    figFile = fullfile(saveDirectory,stem + ".fig");
    savefig(fig,figFile);
    FigureFiles(end+1,1) = string(figFile);
end
end
