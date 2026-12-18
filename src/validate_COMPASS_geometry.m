function Geometry = validate_COMPASS_geometry(ic_file, func_mask_file, atlas_files, strict)
%VALIDATE_COMPASS_GEOMETRY Verify that inputs occupy the same NIfTI grid.
% Dimension equality alone is insufficient: equal-sized NIfTI arrays can
% have different voxel sizes, orientations, origins, or world extents.

if nargin < 4 || isempty(strict)
    strict = true;
end

icInfo = niftiinfo(ic_file);
maskInfo = niftiinfo(func_mask_file);

Geometry = struct();
Geometry.ICFile = string(ic_file);
Geometry.MaskFile = string(func_mask_file);
Geometry.IC = geometry_record(icInfo);
Geometry.FunctionalMask = geometry_record(maskInfo);
Geometry.FunctionalMaskComparison = compare_geometry(icInfo, maskInfo);

fprintf('\nNIfTI geometry validation\n');
fprintf('  Component grid: %s\n', geometry_text(Geometry.IC));
fprintf('  Functional mask: size=%d voxel=%d affine=%d world=%d\n', ...
    Geometry.FunctionalMaskComparison.SizeMatches, ...
    Geometry.FunctionalMaskComparison.VoxelSizeMatches, ...
    Geometry.FunctionalMaskComparison.AffineMatches, ...
    Geometry.FunctionalMaskComparison.WorldBoundsMatch);

enforce_comparison(Geometry.FunctionalMaskComparison, ...
    'functional mask', strict);

Geometry.Atlases = struct('File', {}, 'Geometry', {}, 'Comparison', {});
for k = 1:numel(atlas_files)
    filename = atlas_files{k};
    if ~isfile(filename)
        warning('COMPASS:GeometryAtlasMissing', ...
            'Geometry validation skipped missing atlas: %s', filename);
        continue;
    end

    atlasInfo = niftiinfo(filename);
    rec = struct();
    rec.File = string(filename);
    rec.Geometry = geometry_record(atlasInfo);
    rec.Comparison = compare_geometry(icInfo, atlasInfo);
    Geometry.Atlases(end+1,1) = rec;

    fprintf('  %-38s size=%d voxel=%d affine=%d world=%d\n', ...
        char(string(get_filename(filename))), ...
        rec.Comparison.SizeMatches, ...
        rec.Comparison.VoxelSizeMatches, ...
        rec.Comparison.AffineMatches, ...
        rec.Comparison.WorldBoundsMatch);
    enforce_comparison(rec.Comparison, ...
        "atlas " + string(filename), strict);
end
end

function rec = geometry_record(info)
rec.ImageSize = double(info.ImageSize(1:3));
rec.PixelDimensions = double(info.PixelDimensions(1:3));
rec.Affine = double(info.Transform.T);
rec.WorldBounds = world_bounds(rec.ImageSize, rec.Affine);
end

function cmp = compare_geometry(refInfo, otherInfo)
a = geometry_record(refInfo);
b = geometry_record(otherInfo);
cmp.SizeMatches = isequal(a.ImageSize, b.ImageSize);
cmp.VoxelSizeMaxAbsDifference = max(abs(a.PixelDimensions-b.PixelDimensions));
cmp.VoxelSizeMatches = cmp.VoxelSizeMaxAbsDifference < 1e-5;
cmp.AffineMaxAbsDifference = max(abs(a.Affine(:)-b.Affine(:)));
cmp.AffineMatches = cmp.AffineMaxAbsDifference < 1e-4;
cmp.WorldBoundsMaxAbsDifference = max(abs(a.WorldBounds(:)-b.WorldBounds(:)));
cmp.WorldBoundsMatch = cmp.WorldBoundsMaxAbsDifference < 1e-3;
cmp.AllMatch = cmp.SizeMatches && cmp.VoxelSizeMatches && ...
    cmp.AffineMatches && cmp.WorldBoundsMatch;
end

function bounds = world_bounds(imageSize, affine)
[i,j,k] = ndgrid([0 imageSize(1)-1], ...
    [0 imageSize(2)-1], [0 imageSize(3)-1]);
ijk = [i(:), j(:), k(:), ones(numel(i),1)];
xyz = ijk * affine;
bounds = [min(xyz(:,1:3),[],1); max(xyz(:,1:3),[],1)];
end

function enforce_comparison(cmp, label, strict)
if cmp.AllMatch
    return;
end
message = sprintf(['Component grid does not match %s. size=%d, voxel=%d, ' ...
    'affine=%d (max diff %.6g), world bounds=%d (max diff %.6g).'], ...
    char(string(label)), cmp.SizeMatches, cmp.VoxelSizeMatches, ...
    cmp.AffineMatches, cmp.AffineMaxAbsDifference, ...
    cmp.WorldBoundsMatch, cmp.WorldBoundsMaxAbsDifference);
if strict
    error('COMPASS:GeometryMismatch', '%s', message);
else
    warning('COMPASS:GeometryMismatch', '%s', message);
end
end

function s = geometry_text(rec)
s = sprintf('[%g %g %g], voxel [%g %g %g]', ...
    rec.ImageSize, rec.PixelDimensions);
end

function name = get_filename(pathname)
[~,name,ext] = fileparts(pathname);
if strcmpi(ext,'.gz')
    [~,stem,innerExt] = fileparts(name);
    name = [stem innerExt ext];
else
    name = [name ext];
end
end
