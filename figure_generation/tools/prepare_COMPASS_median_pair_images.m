function MedianPairs = prepare_COMPASS_median_pair_images(Data,imageDirectory)
%PREPARE_COMPASS_MEDIAN_PAIR_IMAGES Select and render median-nearest pairs.
% The selected example for each plotted distribution is the observed
% Hungarian assignment whose absolute spatial correlation is closest to
% the median across all 100 assignments shown in the corresponding boxplot.

arguments
    Data (1,1) struct
    imageDirectory (1,1) string
end

if ~isfolder(imageDirectory), mkdir(imageDirectory); end
environment = make_COMPASS_environment();
giftRoot = fullfile(environment.GiftRoot,"gift","GroupICAT");
if isempty(which('icatb_display_composite'))
    addpath(genpath(char(giftRoot)));
end
if isempty(which('icatb_display_composite'))
    error('COMPASS:MissingGIFTDisplay', ...
        'GIFT display functions were not found beneath %s.',giftRoot);
end

catalog = make_COMPASS_dataset_catalog(environment);
runKeys = strings(numel(catalog),1);
componentFiles = strings(numel(catalog),1);
for k = 1:numel(catalog)
    runKeys(k) = string(catalog(k).Dataset) + "_" + string(catalog(k).Algorithm);
    componentFiles(k) = string(catalog(k).ic_file);
end

parts = cell(9,1);
partIndex = 0;
for k = 1:numel(Data.WithinDatasetOrder)
    dataset = Data.WithinDatasetOrder(k);
    rows = Data.Assignments(Data.Assignments.Scope == "within-dataset" & ...
        Data.Assignments.DisplayLabel == dataset,:);
    partIndex = partIndex + 1;
    parts{partIndex} = select_pair(rows);
end
for a = 1:numel(Data.AlgorithmOrder)
    algorithm = Data.AlgorithmOrder(a);
    for k = 1:numel(Data.AcrossDatasetPairOrder)
        datasetPair = Data.AcrossDatasetPairOrder(k);
        rows = Data.Assignments(Data.Assignments.Scope == "across-dataset" & ...
            Data.Assignments.DatasetPair == datasetPair & ...
            Data.Assignments.Algorithm == algorithm,:);
        partIndex = partIndex + 1;
        parts{partIndex} = select_pair(rows);
    end
end
MedianPairs = vertcat(parts{:});

imageA = strings(height(MedianPairs),1);
imageB = strings(height(MedianPairs),1);
for k = 1:height(MedianPairs)
    runA = MedianPairs.RunA(k);
    runB = MedianPairs.RunB(k);
    fileA = resolve_component_file(runA,runKeys,componentFiles);
    fileB = resolve_component_file(runB,runKeys,componentFiles);
    icA = MedianPairs.IC_A(k);
    icB = MedianPairs.IC_B(k);

    resultA = render_component(fileA,icA,[]);
    resultB = render_component(fileB,icB,resultA.coords);
    stem = sanitize_file_stem(runA + "_IC" + compose('%03d',icA) + ...
        "__" + runB + "_IC" + compose('%03d',icB));
    imageA(k) = fullfile(imageDirectory,stem + "__A.png");
    imageB(k) = fullfile(imageDirectory,stem + "__B.png");
    imwrite(compact_GIFT_triptych(resultA.slices),imageA(k));
    imwrite(compact_GIFT_triptych(resultB.slices),imageB(k));
end
MedianPairs = addvars(MedianPairs,imageA,imageB, ...
    'NewVariableNames',{'ImageA','ImageB'});
end

function selected = select_pair(rows)
if height(rows) ~= 100
    error('COMPASS:InvalidMedianPairGroup', ...
        'Expected 100 assignments; found %d.',height(rows));
end
boxMedian = median(double(rows.AbsSpatialCorr));
[distance,index] = min(abs(double(rows.AbsSpatialCorr)-boxMedian));
selected = rows(index,:);
selected = addvars(selected,boxMedian,double(distance), ...
    'After','AbsSpatialCorr', ...
    'NewVariableNames',{'BoxMedianAbsSpatialCorr','MedianDistance'});
end

function componentFile = resolve_component_file(runKey,runKeys,componentFiles)
index = find(runKeys == runKey,1);
if isempty(index)
    error('COMPASS:UnknownRunKey','No component file is registered for %s.',runKey);
end
componentFile = componentFiles(index);
if ~isfile(componentFile)
    error('COMPASS:MissingComponentFile', ...
        'Component file for %s was not found: %s',runKey,componentFile);
end
end

function result = render_component(componentFile,componentIndex,coords)
volume = sprintf('%s,%d',componentFile,componentIndex);
args = {volume,'convert_to_zscores','yes', ...
    'image_values','absolute value','threshold',1.96,'title',''};
if ~isempty(coords)
    args = [args,{'coords',coords}];
end
result = icatb_display_composite(args{:});
end

function compact = compact_GIFT_triptych(raw)
% Tighten the three GIFT orthogonal views without altering map content.
width = size(raw,2);
edges = round(linspace(1,width+1,4));
targetHeight = 180;
targetWidths = [220 190 190];
gapWidth = 5;
panels = cell(1,3);
for k = 1:3
    panel = raw(:,edges(k):edges(k+1)-1,:);
    panel = trim_dark_border(panel);
    panels{k} = fit_on_black(panel,targetHeight,targetWidths(k));
end
gap = zeros(targetHeight,gapWidth,size(raw,3),'like',raw);
compact = [panels{1} gap panels{2} gap panels{3}];
end

function trimmed = trim_dark_border(panel)
contentMask = any(panel > 0.025,3);
[rows,columns] = find(contentMask);
if isempty(rows)
    trimmed = panel;
    return
end
padding = 2;
rowStart = max(1,min(rows)-padding);
rowEnd = min(size(panel,1),max(rows)+padding);
columnStart = max(1,min(columns)-padding);
columnEnd = min(size(panel,2),max(columns)+padding);
trimmed = panel(rowStart:rowEnd,columnStart:columnEnd,:);
end

function fitted = fit_on_black(panel,targetHeight,targetWidth)
padding = 3;
usableHeight = targetHeight-2*padding;
usableWidth = targetWidth-2*padding;
scale = min(usableHeight/size(panel,1),usableWidth/size(panel,2));
resized = imresize(panel,scale,'bicubic');
fitted = zeros(targetHeight,targetWidth,size(panel,3),'like',panel);
rowStart = floor((targetHeight-size(resized,1))/2)+1;
columnStart = floor((targetWidth-size(resized,2))/2)+1;
fitted(rowStart:rowStart+size(resized,1)-1, ...
    columnStart:columnStart+size(resized,2)-1,:) = resized;
end

function stem = sanitize_file_stem(value)
stem = regexprep(string(value),'[^A-Za-z0-9_-]','_');
end
