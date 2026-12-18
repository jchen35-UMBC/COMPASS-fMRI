function outputFile = prepare_COMPASS_yeo_atlas(sourceFile)
%PREPARE_COMPASS_YEO_ATLAS Resample the official 1-mm labels to the study grid.
arguments
    sourceFile (1,1) string {mustBeFile}
end
[~,name,ext] = fileparts(sourceFile);
assert(name+ext == "Yeo2011_7Networks_MNI152_FreeSurferConformed1mm.nii.gz", ...
    'Use the standard seven-network atlas listed in AnatomicalAtlases/README.md.');
folder = fullfile(fileparts(mfilename('fullpath')),'AnatomicalAtlases');
outputFile = fullfile(folder,'Yeo2011_7Networks_3mm.nii.gz');
ref = niftiinfo(fullfile(folder,'HarvardOxford_cort_prob_3mm.nii.gz'));
src = niftiinfo(sourceFile);
labels = niftiread(src);
assert(ndims(labels)==3 && all(ismember(unique(labels),0:7)), 'Unexpected labels.');
ref.ImageSize = ref.ImageSize(1:3);
ref.PixelDimensions = ref.PixelDimensions(1:3);
ref.Datatype = 'single';
ref.BitsPerPixel = 32;
ref.MultiplicativeScaling = 1;
ref.AdditiveOffset = 0;
ref.Description = 'Yeo 2011 seven networks, nearest-neighbor on COMPASS grid';
% NIfTI affines use zero-based voxel coordinates. Convert to MATLAB indices last.
dims = ref.ImageSize;
[i,j,k] = ndgrid(0:dims(1)-1,0:dims(2)-1,0:dims(3)-1);
world = [i(:),j(:),k(:),ones(numel(i),1)] * ref.Transform.T;
xyz = round(world / src.Transform.T);
idx = sub2ind(size(labels),xyz(:,1)+1,xyz(:,2)+1,xyz(:,3)+1);
map = reshape(single(labels(idx)),dims);
if isfile(outputFile)
    assert(isequal(niftiread(outputFile),map),'Existing Yeo labels differ. File left untouched.');
    return
end
niftiwrite(map,fullfile(folder,'Yeo2011_7Networks_3mm.nii'),ref,'Compressed',true);
end
