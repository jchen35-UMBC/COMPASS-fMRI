function Out = run_COMPASS_ablation_suite(COMPASS, opts)
%RUN_COMPASS_ABLATION_SUITE Run all prespecified threshold ablations.

arguments
    COMPASS (1,1) struct
    opts (1,1) struct = struct()
end
paths=make_COMPASS_analysis_paths();
figure_style=make_COMPASS_figure_style();
opts=set_default(opts,'SaveDirectory',paths.Ablation);
opts=set_default(opts,'FigureDirectory',paths.AblationFigures);
opts=set_default(opts,'RunFullZVariants',true);
opts=set_default(opts,'PrintReport',true);
opts=set_default(opts,'ExportResolution', ...
    figure_style.Export.PNGResolution);

sensitivity_options=struct();
sensitivity_options.RunFullZVariants=logical(opts.RunFullZVariants);
sensitivity_options.PrintReport=logical(opts.PrintReport);
sensitivity_options.PrintTransitionDetails=true;
sensitivity_options.SaveDirectory=string(opts.SaveDirectory);
Sensitivity=run_COMPASS_threshold_sensitivity( ...
    COMPASS,sensitivity_options);

figure_options=struct();
figure_options.Visible="on";
figure_options.ExportResolution=double(opts.ExportResolution);
figure_options.SaveDirectory=string(opts.FigureDirectory);
Figures=plot_COMPASS_threshold_transition_heatmaps( ...
    Sensitivity,figure_options);

Out=struct('Sensitivity',Sensitivity,'Figures',Figures, ...
    'SaveDirectory',string(opts.SaveDirectory), ...
    'FigureDirectory',string(opts.FigureDirectory));
end

function S=set_default(S,name,value)
if ~isfield(S,name)||isempty(S.(name)),S.(name)=value;end
end
