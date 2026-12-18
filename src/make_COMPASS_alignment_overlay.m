function make_COMPASS_alignment_overlay(ic_data, func_mask, cortex_file, ...
    yeo_file, output_file, title_text)
%MAKE_COMPASS_ALIGNMENT_OVERLAY Save orthogonal voxel-content diagnostics.
% Grayscale is the mean absolute component magnitude. Contours show the
% functional mask (yellow), cortical atlas (cyan), and Yeo union (magenta).

func_mask = logical(squeeze(func_mask));
base = mean(abs(single(ic_data)), 4, 'omitnan');
base(~func_mask) = 0;
finite_values = base(isfinite(base) & base > 0);
if isempty(finite_values)
    error('COMPASS:EmptyAlignmentBase', ...
        'Mean absolute component image has no positive finite voxels.');
end
scale = prctile(finite_values, 99);
if ~(isfinite(scale) && scale > 0)
    scale = max(finite_values);
end
base = min(base ./ scale, 1);

cortex = single(niftiread(cortex_file));
if ndims(cortex) == 3
    cortex = reshape(cortex, size(cortex,1), size(cortex,2), size(cortex,3), 1);
end
if max(cortex(:)) > 1.5
    cortex = cortex ./ 100;
end
cortex_support = any(cortex >= 0.25, 4);

yeo_support = false(size(func_mask));
if ~isempty(yeo_file) && isfile(yeo_file)
    yeo = squeeze(niftiread(yeo_file));
    if ndims(yeo) > 3
        yeo = yeo(:,:,:,1);
    end
    yeo_support = yeo > 0;
end

if ~isequal(size(base), size(func_mask), size(cortex_support), size(yeo_support))
    error('COMPASS:AlignmentOverlaySizeMismatch', ...
        'Overlay volumes do not have identical dimensions.');
end

support = func_mask | cortex_support | yeo_support;
[ii,jj,kk] = ind2sub(size(support), find(support));
slice_idx = round([median(ii), median(jj), median(kk)]);

fig = figure('Visible','off', 'Color','w', 'Position',[100 100 1500 500]);
cleanup = onCleanup(@() close(fig));
tiledlayout(fig, 1, 3, 'Padding','compact', 'TileSpacing','compact');

draw_panel(nexttile, squeeze(base(slice_idx(1),:,:))', ...
    squeeze(func_mask(slice_idx(1),:,:))', ...
    squeeze(cortex_support(slice_idx(1),:,:))', ...
    squeeze(yeo_support(slice_idx(1),:,:))', ...
    sprintf('Sagittal i=%d',slice_idx(1)));
draw_panel(nexttile, squeeze(base(:,slice_idx(2),:))', ...
    squeeze(func_mask(:,slice_idx(2),:))', ...
    squeeze(cortex_support(:,slice_idx(2),:))', ...
    squeeze(yeo_support(:,slice_idx(2),:))', ...
    sprintf('Coronal j=%d',slice_idx(2)));
draw_panel(nexttile, squeeze(base(:,:,slice_idx(3)))', ...
    squeeze(func_mask(:,:,slice_idx(3)))', ...
    squeeze(cortex_support(:,:,slice_idx(3)))', ...
    squeeze(yeo_support(:,:,slice_idx(3)))', ...
    sprintf('Axial k=%d',slice_idx(3)));

sgtitle(fig, sprintf('%s | yellow=func, cyan=cortex, magenta=Yeo7', ...
    char(string(title_text))), 'Interpreter','none');
exportgraphics(fig, output_file, 'Resolution', 180);
end

function draw_panel(ax, base, func, cortex, yeo, panel_title)
imagesc(ax, base, [0 1]);
axis(ax, 'image');
axis(ax, 'off');
colormap(ax, gray(256));
hold(ax, 'on');
contour(ax, func, [0.5 0.5], 'Color',[1 0.85 0], 'LineWidth',1.0);
contour(ax, cortex, [0.5 0.5], 'Color',[0 0.85 1], 'LineWidth',1.0);
contour(ax, yeo, [0.5 0.5], 'Color',[1 0 0.8], 'LineWidth',1.0);
title(ax, panel_title, 'Interpreter','none');
end
