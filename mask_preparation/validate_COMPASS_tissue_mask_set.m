function Report = validate_COMPASS_tissue_mask_set(maskDirectory,functionalMask)
%VALIDATE_COMPASS_TISSUE_MASK_SET Validate the 18 required mask inputs.

arguments
    maskDirectory (1,1) string
    functionalMask (1,1) string
end
if ~isfolder(maskDirectory)
    error('COMPASS:MaskPreparation:MissingMaskDirectory', ...
        'Mask directory does not exist: %s',maskDirectory);
end
if ~isfile(functionalMask)
    error('COMPASS:MaskPreparation:MissingFunctionalMask', ...
        'Functional mask does not exist: %s',functionalMask);
end

referenceInfo = niftiinfo(functionalMask);
referenceSize = double(referenceInfo.ImageSize(1:3));
referenceTransform = double(referenceInfo.Transform.T);
labels = ["GM";"GMWMlenient";"WM";"CSF";"Edge"; ...
    "Susceptibility";"Subepe";"OutbrainOnly";"NotGM"];
types = ["mask","prob"];

File = strings(numel(labels)*2,1);
Exists = false(size(File));
DimensionsMatch = false(size(File));
AffineMatches = false(size(File));
FiniteValues = false(size(File));
ValueRangeValid = false(size(File));
BinaryValuesValid = false(size(File));
row = 0;
for label = labels'
    for type = types
        row = row+1;
        baseName = label+"_"+type;
        File(row) = baseName;
        pathName = resolve_nifti(fullfile(maskDirectory,baseName));
        Exists(row) = strlength(pathName) > 0;
        if ~Exists(row), continue; end
        information = niftiinfo(pathName);
        DimensionsMatch(row) = isequal( ...
            double(information.ImageSize(1:3)),referenceSize);
        candidateTransform = double(information.Transform.T);
        AffineMatches(row) = isequal(size(candidateTransform), ...
            size(referenceTransform)) && max(abs( ...
            candidateTransform(:)-referenceTransform(:))) <= 1e-4;
        values = double(niftiread(information));
        FiniteValues(row) = all(isfinite(values(:)));
        ValueRangeValid(row) = FiniteValues(row) && ...
            all(values(:) >= -1e-6 & values(:) <= 1+1e-6);
        if type == "mask"
            BinaryValuesValid(row) = FiniteValues(row) && ...
                all(values(:) == 0 | values(:) == 1);
        else
            BinaryValuesValid(row) = true;
        end
    end
end

Report = table(File,Exists,DimensionsMatch,AffineMatches,FiniteValues, ...
    ValueRangeValid,BinaryValuesValid);
valid = Report.Exists & Report.DimensionsMatch & Report.AffineMatches & ...
    Report.FiniteValues & Report.ValueRangeValid & Report.BinaryValuesValid;
if ~all(valid)
    disp(Report(~valid,:));
    error('COMPASS:MaskPreparation:InvalidMaskSet', ...
        '%d of %d required mask files failed validation.', ...
        nnz(~valid),height(Report));
end
end

function pathName = resolve_nifti(baseName)
candidates = [string(baseName),string(baseName)+".nii", ...
    string(baseName)+".nii.gz"];
pathName = "";
for candidate = candidates
    if isfile(candidate)
        pathName = candidate;
        return
    end
end
end
