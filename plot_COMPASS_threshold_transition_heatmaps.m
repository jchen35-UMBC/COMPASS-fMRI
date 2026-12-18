function Figures = plot_COMPASS_threshold_transition_heatmaps(Sensitivity, opts)
%PLOT_COMPASS_THRESHOLD_TRANSITION_HEATMAPS Visualize priority transitions.
% Cell color is the number of components whose A-E priority class changed
% relative to the reference configuration. Cell text reports the dominant
% exact transition directions, such as B->C. This function is diagnostic
% only and does not alter COMPASS results.

arguments
    Sensitivity (1,1) struct
    opts (1,1) struct = struct()
end

Style=make_COMPASS_figure_style();
opts=option_defaults(opts,struct( ...
    'SaveDirectory',"", ...
    'Visible',"on", ...
    'ExportResolution',Style.Export.PNGResolution, ...
    'FocusedVariants',[ ...
        "cortex_0p30","cortex_0p50", ...
        "artifact_0p55","artifact_0p65", ...
        "lenient_bundle","strict_bundle", ...
        "active_z_1p64","active_z_2p33"]));
opts.SaveDirectory=string(opts.SaveDirectory);
opts.Visible=string(opts.Visible);
opts.FocusedVariants=string(opts.FocusedVariants(:));

required_fields=["Variants","TransitionSummary","ComponentTransitions"];
for field=required_fields
    if ~isfield(Sensitivity,field)
        error('COMPASS:MissingThresholdTransitionData', ...
            ['Sensitivity output is missing %s. Rerun validation section ' ...
            'V6 with the updated threshold-sensitivity function.'],field);
    end
end

Summary=Sensitivity.TransitionSummary;
Summary.Variant=string(Summary.Variant);
Summary.Run=string(Summary.Run);
Summary.TopTransition1=string(Summary.TopTransition1);
Summary.TopTransition2=string(Summary.TopTransition2);

run_order=[ ...
    "BSNIP2_ERBM","BSNIP2_InfoMax", ...
    "GSP_ERBM","GSP_InfoMax", ...
    "HCP_ERBM","HCP_InfoMax"];
missing_runs=setdiff(run_order,unique(Summary.Run),'stable');
if ~isempty(missing_runs)
    error('COMPASS:MissingThresholdSensitivityRuns', ...
        'Transition summary is missing run(s): %s.', ...
        strjoin(missing_runs,', '));
end

variant_order=[Sensitivity.Variants.Name];
variant_order=string(variant_order(:));
variant_order(variant_order=="reference")=[];
variant_order=variant_order(ismember(variant_order,unique(Summary.Variant)));
if isempty(variant_order)
    error('COMPASS:NoThresholdSensitivityVariants', ...
        'No non-reference sensitivity variants were found.');
end

missing_focused=setdiff(opts.FocusedVariants,variant_order,'stable');
if ~isempty(missing_focused)
    error('COMPASS:MissingFocusedThresholdVariants', ...
        ['Focused heatmap variant(s) are unavailable: %s. Run validation ' ...
        'section V6 to include the activation-z variants.'], ...
        strjoin(missing_focused,', '));
end

[full_figure,full_matrix]=make_transition_heatmap( ...
    Summary,variant_order,run_order,1, ...
    "All prespecified threshold perturbations");
[focused_figure,focused_matrix]=make_transition_heatmap( ...
    Summary,opts.FocusedVariants,run_order,2, ...
    "Perturbations that alter priority classifications");
set(full_figure,'Visible',opts.Visible);
set(focused_figure,'Visible',opts.Visible);

Figures=struct();
Figures.FullFigure=full_figure;
Figures.FocusedFigure=focused_figure;
Figures.RunOrder=run_order;
Figures.FullVariantOrder=variant_order;
Figures.FocusedVariantOrder=opts.FocusedVariants;
Figures.FullChangedCountMatrix=full_matrix;
Figures.FocusedChangedCountMatrix=focused_matrix;
Figures.FullPng=""; Figures.FullPdf="";
Figures.FocusedPng=""; Figures.FocusedPdf="";

if strlength(opts.SaveDirectory)>0
    if ~isfolder(opts.SaveDirectory),mkdir(opts.SaveDirectory);end
    fullFiles=export_COMPASS_figure(full_figure,opts.SaveDirectory, ...
        "threshold_transition_heatmap_all_variants", ...
        PNGResolution=opts.ExportResolution);
    focusedFiles=export_COMPASS_figure(focused_figure,opts.SaveDirectory, ...
        "threshold_transition_heatmap_focused", ...
        PNGResolution=opts.ExportResolution);
    Figures.FullPng=fullFiles(1);
    Figures.FullPdf=fullFiles(2);
    Figures.FocusedPng=focusedFiles(1);
    Figures.FocusedPdf=focusedFiles(2);
    savefig(full_figure,fullfile(opts.SaveDirectory, ...
        'threshold_transition_heatmap_all_variants.fig'));
    savefig(focused_figure,fullfile(opts.SaveDirectory, ...
        'threshold_transition_heatmap_focused.fig'));

    fprintf('\nThreshold-transition figures saved to: %s\n', ...
        opts.SaveDirectory);
end
end

function [fig,changed_matrix]=make_transition_heatmap( ...
    Summary,variant_order,run_order,number_transition_labels,figure_subtitle)
n_variants=numel(variant_order); n_runs=numel(run_order);
changed_matrix=nan(n_variants,n_runs);
annotations=strings(n_variants,n_runs);

for i=1:n_variants
    for j=1:n_runs
        selected=Summary.Variant==variant_order(i) & Summary.Run==run_order(j);
        if sum(selected)~=1
            error('COMPASS:ThresholdTransitionSummaryCardinality', ...
                'Expected one summary row for variant %s and run %s.', ...
                variant_order(i),run_order(j));
        end
        row=Summary(selected,:);
        changed_matrix(i,j)=row.ChangedClassCount;
        if row.ChangedClassCount==0
            annotations(i,j)="0";
        else
            lines="n="+string(row.ChangedClassCount);
            if number_transition_labels>=1 && strlength(row.TopTransition1)>0
                lines(end+1)=row.TopTransition1+": "+ ...
                    string(row.TopTransition1Count); %#ok<AGROW>
            end
            if number_transition_labels>=2 && strlength(row.TopTransition2)>0
                lines(end+1)=row.TopTransition2+": "+ ...
                    string(row.TopTransition2Count); %#ok<AGROW>
            end
            annotations(i,j)=strjoin(lines,newline);
        end
    end
end

Style=make_COMPASS_figure_style();
figure_height=max(4.6,1.65+0.38*n_variants);
fig=figure('Color','w','Units','inches', ...
    'Position',[1 1 Style.Figure.FullWidthInches figure_height]);
ax=axes(fig);
maximum=max(changed_matrix,[],'all','omitnan');
imagesc(ax,changed_matrix,[0 max(1,maximum)]);
axis(ax,'tight');
ax.YDir='normal';
ax.XTick=1:n_runs;
ax.XTickLabel={ ...
    'BSNIP2 / ERBM','BSNIP2 / InfoMax', ...
    'GSP / ERBM','GSP / InfoMax', ...
    'HCP / ERBM','HCP / InfoMax'};
ax.YTick=1:n_variants;
ax.YTickLabel=variant_display_labels(variant_order);
ax.TickLabelInterpreter='none';
ax.TickLength=[0 0];

colormap(ax,white_to_color_colormap(256,Style.Color.Blue));
bar=colorbar(ax);
bar.Label.String='Components changing priority class';
bar.Label.FontName=char(Style.Font.Name);
bar.Label.FontSize=Style.Font.AxisLabel;
bar.Label.Color=Style.Neutral.Text;
bar.FontName=char(Style.Font.Name);
bar.FontSize=Style.Font.Tick;
bar.Color=Style.Neutral.Axis;

style_COMPASS_axes(ax,Grid=false);
ax.TickLength=[0 0];
xtickangle(ax,30);
titleHandle=title(ax,'Threshold sensitivity of COMPASS priority classes', ...
    'FontSize',Style.Font.FigureTitle,'FontWeight','normal');
titleHandle.FontName=char(Style.Font.Name);
subtitleText=sprintf('%s\nColor: changed count; text: leading transition(s)', ...
    figure_subtitle);
subtitleHandle=subtitle(ax,subtitleText, ...
    'FontSize',Style.Font.Tick);
subtitleHandle.FontName=char(Style.Font.Name);
subtitleHandle.Color=Style.Neutral.Text;
xlabel(ax,'Dataset and algorithm');
ylabel(ax,'Prespecified perturbation');

hold(ax,'on');
for boundary=[2.5 4.5]
    xline(ax,boundary,'Color',Style.Neutral.Axis, ...
        'LineWidth',Style.Line.EmphasisWidth,'Alpha',0.75);
end
for i=1:n_variants
    for j=1:n_runs
        if maximum>0 && changed_matrix(i,j)>=0.58*maximum
            text_color=[1 1 1];
        else
            text_color=Style.Neutral.Text;
        end
        if number_transition_labels==1
            font_size=Style.Font.Annotation;
        else
            font_size=max(7,Style.Font.Annotation-0.5);
        end
        text(ax,j,i,annotations(i,j),'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontName',char(Style.Font.Name), ...
            'FontSize',font_size,'FontWeight','bold', ...
            'Color',text_color,'Interpreter','none');
    end
end
hold(ax,'off');
end

function labels=variant_display_labels(variants)
labels=strings(size(variants));
for k=1:numel(variants)
    switch variants(k)
        case "cortex_0p30", labels(k)="Cortical eligibility 0.30";
        case "cortex_0p50", labels(k)="Cortical eligibility 0.50";
        case "domain_0p20", labels(k)="Domain coverage 0.20";
        case "domain_0p35", labels(k)="Domain coverage 0.35";
        case "artifact_0p55", labels(k)="Artifact dominance 0.55";
        case "artifact_0p65", labels(k)="Artifact dominance 0.65";
        case "minor_frag_0p5pct", labels(k)="Minor-fragment cutoff 0.5%";
        case "minor_frag_2pct", labels(k)="Minor-fragment cutoff 2%";
        case "ventricle_0p20", labels(k)="Ventricle exclusion 0.20";
        case "ventricle_0p30", labels(k)="Ventricle exclusion 0.30";
        case "lenient_bundle", labels(k)="Lenient bundle";
        case "strict_bundle", labels(k)="Strict bundle";
        case "active_z_1p64", labels(k)="Activation |z| = 1.64";
        case "active_z_2p33", labels(k)="Activation |z| = 2.33";
        otherwise, labels(k)=replace(variants(k),"_"," ");
    end
end
end

function map=white_to_color_colormap(number_colors,target)
fractions=[0 0.30 0.65 1]';
strength=[0.04 0.25 0.60 1]';
anchors=(1-strength).*ones(numel(strength),3)+strength.*target;
xi=linspace(0,1,number_colors);
map=interp1(fractions,anchors,xi,'linear');
end

function opts=option_defaults(opts,defaults)
names=fieldnames(defaults);
for k=1:numel(names)
    if ~isfield(opts,names{k}) || isempty(opts.(names{k}))
        opts.(names{k})=defaults.(names{k});
    end
end
end
