function Out = merge_COMPASS_config(Base,Override,pathName)
%MERGE_COMPASS_CONFIG Strict recursive configuration merge.
% Unknown fields are rejected so misspelled sensitivity settings cannot be
% silently ignored.

if nargin < 3 || strlength(string(pathName)) == 0
    pathName = "COMPASS";
else
    pathName = string(pathName);
end
if isempty(Override)
    Out = Base;
    return;
end
if ~isstruct(Base) || ~isstruct(Override) || ~isscalar(Base) || ~isscalar(Override)
    error('COMPASS:InvalidConfigMerge', ...
        'Base and override at %s must be scalar structures.',pathName);
end

Out = Base;
names = fieldnames(Override);
for k = 1:numel(names)
    fieldName = names{k};
    fieldPath = pathName + "." + string(fieldName);
    if ~isfield(Base,fieldName)
        error('COMPASS:UnknownConfigField', ...
            'Unknown configuration field: %s',fieldPath);
    end
    baseValue = Base.(fieldName);
    overrideValue = Override.(fieldName);
    if isstruct(baseValue)
        if ~isstruct(overrideValue)
            error('COMPASS:InvalidConfigOverride', ...
                'Configuration field %s must be a structure.',fieldPath);
        end
        Out.(fieldName) = merge_COMPASS_config( ...
            baseValue,overrideValue,fieldPath);
    else
        Out.(fieldName) = overrideValue;
    end
end
end
