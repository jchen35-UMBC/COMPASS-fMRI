function [ic_data, header] = load_IC_spatial_maps(fileName)
%LOAD_IC_SPATIAL_MAPS Read a four-dimensional component NIfTI with GIFT.

if ~isfile(fileName)
    error('COMPASS:MissingSpatialInput', ...
        'Spatial component file does not exist: %s', string(fileName));
end

[ic_data, header] = icatb_read_data(fileName);
if ndims(ic_data) ~= 4
    error('COMPASS:InvalidSpatialData', ...
        'Expected a four-dimensional component image: %s', string(fileName));
end

fprintf('Loaded %d components on a %d x %d x %d grid.\n', ...
    size(ic_data,4), size(ic_data,1), size(ic_data,2), size(ic_data,3));
end
