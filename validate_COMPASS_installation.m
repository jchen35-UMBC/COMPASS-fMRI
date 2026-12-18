function report = validate_COMPASS_installation(environment, options)
%VALIDATE_COMPASS_INSTALLATION Check software, atlas, and data dependencies.

arguments
    environment (1,1) struct = make_COMPASS_environment()
    options.RequireManuscriptData (1,1) logical = false
    options.ThrowOnFailure (1,1) logical = false
end

names = [ ...
    "MATLAB NIfTI reader"
    "Image Processing Toolbox"
    "Statistics and Machine Learning Toolbox"
    "GIFT"
    "Harvard-Oxford cortical atlas"
    "Harvard-Oxford subcortical atlas"
    "Cerebellar atlas"
    "Yeo 7-network atlas"
    ];
available = [ ...
    exist('niftiread','file') == 2
    exist('bwconncomp','file') == 2
    exist('matchpairs','file') == 2
    exist('icatb_read_data','file') == 2
    isfile(fullfile(environment.AtlasDirectory, ...
        "HarvardOxford_cort_prob_3mm.nii.gz"))
    isfile(fullfile(environment.AtlasDirectory, ...
        "HarvardOxford_sub_prob_3mm.nii.gz"))
    isfile(fullfile(environment.AtlasDirectory, ...
        "Cerebellum_MNIfnirt_prob_3mm.nii.gz"))
    isfile(fullfile(environment.AtlasDirectory, ...
        "Yeo2011_7Networks_3mm.nii.gz"))
    ];
details = [ ...
    "niftiread"
    "bwconncomp"
    "matchpairs"
    string(environment.GiftRoot)
    string(environment.AtlasDirectory)
    string(environment.AtlasDirectory)
    string(environment.AtlasDirectory)
    string(environment.AtlasDirectory)
    ];

report = table(names, available, details, ...
    'VariableNames', {'Dependency','Available','LocationOrFunction'});

if options.RequireManuscriptData
    catalog = make_COMPASS_dataset_catalog(environment);
    manuscriptData = table( ...
        "Six manuscript decompositions", ...
        all([catalog.AllConfiguredInputsAvailable]), ...
        string(environment.DataRoot), ...
        'VariableNames', report.Properties.VariableNames);
    report = [report; manuscriptData];
end

disp(report);
if options.ThrowOnFailure && any(~report.Available)
    missing = report.Dependency(~report.Available);
    error('COMPASS:MissingDependency', ...
        'Missing COMPASS dependencies: %s', strjoin(missing, ', '));
end
end
