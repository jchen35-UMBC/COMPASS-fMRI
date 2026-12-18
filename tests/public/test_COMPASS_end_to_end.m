function tests = test_COMPASS_end_to_end
%TEST_COMPASS_END_TO_END Known-answer fixture through the public runner.
tests = functiontests(localfunctions);
end

function testSyntheticDatasetProducesExpectedIntegratedProfile(testCase)
root = tempname;
mkdir(root);
cleanup = onCleanup(@() remove_fixture(root));

dims = [9 9 9];
signal = false(dims);
signal(2:3,3:5,3:5) = true;
signal(7:8,3:5,3:5) = true;
artifact = false(dims);
artifact(4:6,4:6,4:6) = true;

componentMaps = zeros([dims 2],'single');
componentMaps(:,:,:,1) = 10 * single(signal);
componentMaps(:,:,:,2) = 10 * single(artifact);
functionalMask = true(dims);

time = (0:79)';
timecourses = [sin(2*pi*3*time/80), cos(2*pi*4*time/80)];

componentFile = fullfile(root,'synthetic_components.nii');
temporalFile = fullfile(root,'synthetic_timecourses.nii');
maskFile = fullfile(root,'synthetic_functional_mask.nii');
maskDirectory = fullfile(root,'tissue_masks');
atlasDirectory = fullfile(root,'atlases');
mkdir(maskDirectory);
mkdir(atlasDirectory);

niftiwrite(componentMaps,componentFile);
niftiwrite(single(reshape(timecourses,[80 1 1 2])),temporalFile);
niftiwrite(uint8(functionalMask),maskFile);
write_tissue_fixture(maskDirectory,signal,artifact);
write_atlas_fixture(atlasDirectory,signal,artifact);

cfg = struct();
cfg.name = 'Synthetic';
cfg.algorithm = 'KnownAnswer';
cfg.ResultsPrefix = 'Synthetic_KnownAnswer';
cfg.ic_file = componentFile;
cfg.ic_temporal_file = temporalFile;
cfg.func_mask_file = maskFile;
cfg.mask_dir = maskDirectory;
cfg.AtlasDir = atlasDirectory;
cfg.TR = 2.0;
cfg.UseNativeNiftiReader = isempty(which('icatb_read_data'));
cfg.ExpectedNComponents = 2;
cfg.ManualMNIAffine = [3 0 0 -12; 0 3 0 -12; 0 0 3 -12; 0 0 0 1];
cfg.StrictGeometryValidation = true;
cfg.GenerateAlignmentOverlay = false;
cfg.SaveResult = false;

result = run_COMPASS_dataset(cfg);
priority = sortrows(result.ComponentPriorityTable,'IC');

verifySize(testCase,result.ic_data,[dims 2]);
verifySize(testCase,result.TemporalEval.TimeCourses,[80 2]);
verifyEqual(testCase,result.T_tissue.TissueTier,[1;4]);
verifyEqual(testCase,result.T_tissue.SignalActivation(1),1,'AbsTol',1e-12);
verifyEqual(testCase,result.T_tissue.ArtifactActivation(2),1,'AbsTol',1e-12);
verifyEqual(testCase,result.T_spatial.SpatialTier,[1;1]);
verifyEqual(testCase,result.T_temporal.TemporalTier,[1;1]);
verifyEqual(testCase,result.T_anatomy.CortexActivationFrac(1),1, ...
    'AbsTol',1e-12);
verifyTrue(testCase,result.T_anatomy.VentricleAdjacentFlag(2));
verifyEqual(testCase,extractBefore(string(priority.PriorityClass),':'), ...
    ["A";"E"]);

[result,assignment] = assign_COMPASS_functional_domains( ...
    result,struct('verbose',false));
visual = assignment.LongTable.Domain == "Visual";
verifyTrue(testCase,assignment.LongTable.Included( ...
    visual & assignment.LongTable.IC == 1));
verifyFalse(testCase,any(assignment.LongTable.Included( ...
    assignment.LongTable.IC == 2)));
verifyEqual(testCase,result.FunctionalDomainAssignment.DomainComponentIDs.VI,1);

clear cleanup;
end

function write_tissue_fixture(root,signal,artifact)
regions = { ...
    'GM',signal;'GMWMlenient',false(size(signal)); ...
    'WM',false(size(signal));'CSF',artifact; ...
    'Edge',false(size(signal));'Susceptibility',false(size(signal)); ...
    'Subepe',false(size(signal));'OutbrainOnly',false(size(signal)); ...
    'NotGM',false(size(signal))};
for k = 1:size(regions,1)
    label = regions{k,1};
    mask = regions{k,2};
    niftiwrite(uint8(mask),fullfile(root,label + "_mask.nii"), ...
        'Compressed',true);
    niftiwrite(single(mask),fullfile(root,label + "_prob.nii"), ...
        'Compressed',true);
end
end

function write_atlas_fixture(root,signal,artifact)
dims = size(signal);
cortical = zeros([dims 48],'single');
cortical(:,:,:,1) = single(signal);
subcortical = zeros([dims 21],'single');
subcortical(:,:,:,3) = single(artifact);
cerebellum = zeros(dims,'single');
yeo7 = zeros(dims,'uint8');
yeo7(signal) = 1;

niftiwrite(cortical,fullfile(root, ...
    'HarvardOxford_cort_prob_3mm.nii'),'Compressed',true);
niftiwrite(subcortical,fullfile(root, ...
    'HarvardOxford_sub_prob_3mm.nii'),'Compressed',true);
niftiwrite(cerebellum,fullfile(root, ...
    'Cerebellum_MNIfnirt_prob_3mm.nii'),'Compressed',true);
niftiwrite(yeo7,fullfile(root, ...
    'Yeo2011_7Networks_3mm.nii'),'Compressed',true);
end

function remove_fixture(root)
if isfolder(root)
    rmdir(root,'s');
end
end
