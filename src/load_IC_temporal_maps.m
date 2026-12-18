function [temporal_data, header] = load_IC_temporal_maps(fileName)
%LOAD_IC_TEMPORAL_MAPS Read component time courses with GIFT.

if ~isfile(fileName)
    error('COMPASS:MissingTemporalInput', ...
        'Temporal input file does not exist: %s', string(fileName));
end

[temporal_data, header] = icatb_read_data(fileName);
if isempty(temporal_data)
    error('COMPASS:InvalidTemporalInput', ...
        'Temporal input is empty: %s', string(fileName));
end

fprintf('Loaded component time-course data with size %s.\n', ...
    mat2str(size(temporal_data)));
end
