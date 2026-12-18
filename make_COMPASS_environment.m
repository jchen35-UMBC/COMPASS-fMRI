function environment = make_COMPASS_environment(overrides)
%MAKE_COMPASS_ENVIRONMENT Resolve data, output, atlas, and GIFT locations.
%   ENVIRONMENT = MAKE_COMPASS_ENVIRONMENT() derives portable defaults from
%   the location of this file. Paths can be supplied in OVERRIDES or through
%   the environment variables COMPASS_DATA_ROOT, COMPASS_OUTPUT_ROOT, and
%   COMPASS_GIFT_ROOT. COMPASS_CLUSTER_ROOT optionally identifies the remote
%   template-utility workspace used when generating MOO-ICAR batches.
%   Explicit overrides take precedence.

if nargin < 1 || isempty(overrides)
    overrides = struct();
end
if ~isstruct(overrides) || ~isscalar(overrides)
    error('COMPASS:InvalidEnvironment', ...
        'Environment overrides must be a scalar struct.');
end

suiteRoot = string(fileparts(mfilename('fullpath')));
dataRoot = environment_value( ...
    "COMPASS_DATA_ROOT", fileparts(suiteRoot));
dataRoot = explicit_value(overrides, 'DataRoot', dataRoot);
outputRoot = environment_value( ...
    "COMPASS_OUTPUT_ROOT", fullfile(dataRoot, "COMPASS_Final_Analysis"));
outputRoot = explicit_value(overrides, 'OutputRoot', outputRoot);

defaultGiftRoot = fullfile(fileparts(dataRoot), ...
    "GroupICATv4.0c_standalone_Win64");
giftRoot = environment_value("COMPASS_GIFT_ROOT", defaultGiftRoot);
giftRoot = explicit_value(overrides, 'GiftRoot', giftRoot);
clusterRoot = environment_value("COMPASS_CLUSTER_ROOT", "");
clusterRoot = explicit_value(overrides, 'ClusterRoot', clusterRoot);

environment = struct();
environment.SuiteRoot = suiteRoot;
environment.DataRoot = dataRoot;
environment.OutputRoot = outputRoot;
environment.TimecourseRoot = environment_value("COMPASS_TIMECOURSE_ROOT", ...
    fullfile(dataRoot,"COMPASS_Final_Analysis","Inputs","Timecourses"));
environment.AtlasDirectory = fullfile(suiteRoot, "AnatomicalAtlases");
environment.GiftRoot = giftRoot;
environment.ClusterRoot = clusterRoot;
environment.NeuromarkNifti = fullfile( ...
    dataRoot, "Neuromark", "neuromark_53.nii");
environment.NeuromarkMembership = fullfile( ...
    giftRoot, "gift", "GroupICAT", "icatb", "icatb_templates", ...
    "Neuromark_fMRI_1.0.txt");
environment.NeuromarkGridReference = fullfile( ...
    dataRoot, "Output_GSP_All_InfoMax", "GSP_InfoMaxMask.nii");

environment = merge_environment(environment, overrides);
end

function value = environment_value(variableName, defaultValue)
value = string(getenv(variableName));
if strlength(value) == 0
    value = string(defaultValue);
end
end

function value = explicit_value(overrides, name, defaultValue)
value = string(defaultValue);
if isfield(overrides, name) && ~isempty(overrides.(name))
    value = string(overrides.(name));
end
end

function environment = merge_environment(environment, overrides)
names = fieldnames(overrides);
unknown = setdiff(names, fieldnames(environment));
if ~isempty(unknown)
    error('COMPASS:InvalidEnvironment', ...
        'Unknown environment field(s): %s', strjoin(unknown, ', '));
end
for k = 1:numel(names)
    name = names{k};
    if ~isempty(overrides.(name))
        environment.(name) = string(overrides.(name));
    end
end
end
