function Style = make_COMPASS_figure_style()
%MAKE_COMPASS_FIGURE_STYLE Canonical visual style for COMPASS figures.
% This function is the single source of truth for manuscript and
% presentation colors, typography, line conventions, dimensions, and
% export resolution. Scientific calculations must not depend on it.

persistent CachedStyle
if ~isempty(CachedStyle)
    Style = CachedStyle;
    return
end

Style = struct();
Style.Name = "COMPASS publication style";
Style.Version = "1.2";

% Categorical colors match the approved COMPASS presentation deck. These
% values are intentionally centralized so manuscript and presentation
% figures do not drift when they are regenerated.
Style.Color.Green = hex_to_rgb("#00B050");
Style.Color.Blue = hex_to_rgb("#0070C0");
Style.Color.Orange = hex_to_rgb("#FFC000");
Style.Color.Red = hex_to_rgb("#FF0000");
Style.Color.Purple = hex_to_rgb("#7030A0");
Style.Color.Cyan = hex_to_rgb("#17BECF");
Style.Color.Brown = hex_to_rgb("#8C564B");
Style.Color.Pink = hex_to_rgb("#E377C2");
Style.Color.Olive = hex_to_rgb("#BCBD22");
Style.Color.Gray = hex_to_rgb("#7F7F7F");
Style.Color.LightGray = hex_to_rgb("#A5A5A5");
Style.Color.Navy = hex_to_rgb("#12324A");
Style.Color.Teal = hex_to_rgb("#0A8C87");
Style.Color.LightBlue = hex_to_rgb("#46B1E1");

% Algorithms. When an algorithm and a tier/priority are both shown in one
% panel, use these line and marker conventions for the algorithm and reserve
% color for the tier/priority.
Style.Algorithm.Names = ["ERBM","InfoMax"];
Style.Algorithm.Colors = [Style.Color.Green;Style.Color.Blue];
Style.Algorithm.ERBM = Style.Color.Green;
Style.Algorithm.InfoMax = Style.Color.Blue;
Style.Algorithm.LineStyles = ["-","--"];
Style.Algorithm.Markers = ["o","s"];

% Datasets.
Style.Dataset.Names = ["BSNIP2","GSP","HCP"];
Style.Dataset.Colors = [Style.Color.Blue;Style.Color.Green;Style.Color.Red];
Style.Dataset.BSNIP2 = Style.Color.Blue;
Style.Dataset.GSP = Style.Color.Green;
Style.Dataset.HCP = Style.Color.Red;

% Cross-dataset pair colors reproduce the approved reproducibility slides.
% Algorithm identity remains separate: ERBM is green and InfoMax is blue.
Style.DatasetPair.Names = ["GSP-BSNIP2","GSP-HCP","BSNIP2-HCP"];
Style.DatasetPair.Colors = [Style.Color.LightBlue;Style.Color.Orange; ...
    Style.Color.Purple];
Style.DatasetPair.GSP_BSNIP2 = Style.Color.LightBlue;
Style.DatasetPair.GSP_HCP = Style.Color.Orange;
Style.DatasetPair.BSNIP2_HCP = Style.Color.Purple;

% Ordered pillar tiers and non-ordinal priority classes.
Style.Tier.Labels = ["Tier 1","Tier 2","Tier 3","Tier 4"];
Style.Tier.Colors = [Style.Color.Green;Style.Color.Blue; ...
    Style.Color.Orange;Style.Color.Red];
Style.Priority.Labels = ["A","B","C","D","E"];
Style.Priority.Colors = [Style.Color.Green;Style.Color.Blue; ...
    Style.Color.Orange;Style.Color.Purple;Style.Color.Red];

% Dominant-anatomy colors and ordering used in the characterization
% overview figures. The ordering is part of the visual contract.
Style.Anatomy.Labels = ["Cortex","Subcortical","White matter", ...
    "Brainstem","Cerebellum","Ventricle"];
Style.Anatomy.SourceLabels = ["Cortex","SubcorticalGray","WhiteMatter", ...
    "Brainstem","Cerebellum","Ventricle"];
Style.Anatomy.Colors = [Style.Color.Green;Style.Color.Blue; ...
    Style.Color.LightGray;Style.Color.Purple;Style.Color.Orange; ...
    Style.Color.Red];

% General quantitative series and trajectory colors. These colors identify
% measures or individual trajectories, not algorithms, datasets, or tiers.
Style.Measure.Primary = Style.Color.Blue;
Style.Measure.Secondary = Style.Color.Orange;
Style.Measure.Tertiary = Style.Color.Green;
Style.Measure.Quaternary = Style.Color.Purple;
Style.Trajectory.Colors = [ ...
    Style.Color.Blue;Style.Color.Green;Style.Color.Red; ...
    Style.Color.Purple;Style.Color.Orange;Style.Color.Cyan; ...
    Style.Color.Brown;Style.Color.Pink;Style.Color.Gray; ...
    Style.Color.Olive];

% Neutral graphical elements.
Style.Neutral.Text = Style.Color.Navy;
Style.Neutral.Axis = hex_to_rgb("#526274");
Style.Neutral.Grid = hex_to_rgb("#DDE7ED");
Style.Neutral.Reference = hex_to_rgb("#737373");
Style.Neutral.Background = [1 1 1];

% Arial is robust across MATLAB, PDF export, PowerPoint, and LaTeX figure
% inclusion. Sizes are intended to remain within 8--12 pt at final size.
Style.Font.Name = "Arial";
Style.Font.Tick = 8.5;
Style.Font.AxisLabel = 9.5;
Style.Font.Legend = 8;
Style.Font.PanelTitle = 10;
Style.Font.FigureTitle = 11;
Style.Font.Annotation = 8;

Style.Line.AxisWidth = 0.75;
Style.Line.DataWidth = 1.5;
Style.Line.EmphasisWidth = 1.8;
Style.Line.ReferenceWidth = 1.0;
Style.Line.MarkerSize = 5;
Style.Line.GridAlpha = 0.35;
Style.Line.BandAlpha = 0.14;

% Springer-style manuscript dimensions. These bounds keep 300-DPI PNGs
% near 2100 pixels wide instead of producing oversized raster files.
Style.Figure.SingleColumnWidthInches = 3.35;
Style.Figure.FullWidthInches = 7.05;
Style.Figure.TwoPanelHeightInches = 3.55;
Style.Figure.FourPanelHeightInches = 5.60;
Style.Figure.ExampleGridHeightInches = 5.25;
Style.Figure.Background = Style.Neutral.Background;

Style.Export.PNGResolution = 300;
Style.Export.PDFContentType = "vector";

validate_style(Style);
CachedStyle = Style;
end

function rgb = hex_to_rgb(value)
value = erase(string(value),"#");
if strlength(value) ~= 6
    error('COMPASS:InvalidFigureColor', ...
        'Expected a six-character hexadecimal color; received %s.',value);
end
rgb = [hex2dec(extractBetween(value,1,2)), ...
       hex2dec(extractBetween(value,3,4)), ...
       hex2dec(extractBetween(value,5,6))] ./ 255;
rgb = double(rgb);
end

function validate_style(Style)
colorMatrices = {Style.Algorithm.Colors,Style.Dataset.Colors, ...
    Style.DatasetPair.Colors, ...
    Style.Tier.Colors,Style.Priority.Colors,Style.Anatomy.Colors, ...
    Style.Trajectory.Colors};
for k = 1:numel(colorMatrices)
    values = colorMatrices{k};
    if size(values,2) ~= 3 || any(~isfinite(values),'all') || ...
            any(values < 0,'all') || any(values > 1,'all')
        error('COMPASS:InvalidFigureStyle', ...
            'Every centralized color must be a finite RGB triplet in [0,1].');
    end
end
if Style.Export.PNGResolution ~= 300
    error('COMPASS:InvalidFigureStyle', ...
        'The canonical COMPASS manuscript PNG resolution must be 300 DPI.');
end
end
