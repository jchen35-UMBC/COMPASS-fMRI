function func_mask = load_func_mask(fileName)
%LOAD_FUNC_MASK Read and validate a three-dimensional functional mask.

if ~isfile(fileName)
    error('COMPASS:MissingFunctionalMask', ...
        'Functional mask does not exist: %s', string(fileName));
end

func_mask = double(niftiread(fileName));
func_mask = squeeze(func_mask);
if ndims(func_mask) ~= 3 || ~any(func_mask(:) > 0)
    error('COMPASS:InvalidFunctionalMask', ...
        'Functional mask must be a nonempty three-dimensional image.');
end
end
