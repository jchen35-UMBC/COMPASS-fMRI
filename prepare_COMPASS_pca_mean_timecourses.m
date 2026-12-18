function [Manifest, FrameCounts] = prepare_COMPASS_pca_mean_timecourses(pcaRoot,options)
%PREPARE_COMPASS_PCA_MEAN_TIMECOURSES Reconstruct the six study temporal inputs.
%   PCA files must come from the same GIFT runs as the local spatial maps.
%   The first 10 HCP frames are excluded before within-subject calibration.
%   Each retained frame uses all participants with an observation at that index.
%   Only participant means and per-frame contributor counts are written.

arguments
    pcaRoot (1,1) string
    options.Environment (1,1) struct = make_COMPASS_environment()
    options.RunKeys (1,:) string = strings(1,0)
    options.Overwrite (1,1) logical = false
end

env = setup_COMPASS(options.Environment);
catalog = make_COMPASS_dataset_catalog(env);
keys = string({catalog.ResultsPrefix});
if ~isempty(options.RunKeys)
    assert(all(ismember(options.RunKeys,keys)), ...
        'COMPASS:UnknownRunKey','RunKeys must be drawn from the manuscript catalog.');
    catalog = catalog(ismember(keys,options.RunKeys));
end
destinations = string({catalog.ic_temporal_file});
assert(options.Overwrite || ~any(isfile(destinations)), ...
    'COMPASS:PcaMeanOutputExists','Use Overwrite=true to replace existing reconstructed means.');
assert(isfolder(pcaRoot),'COMPASS:MissingPcaRoot','PCA archive not found: %s',pcaRoot);
if ~isfolder(env.TimecourseRoot), mkdir(env.TimecourseRoot); end
temporaryDirectory = string(tempname(env.TimecourseRoot));
mkdir(temporaryDirectory);

icatb_defaults;
global DETRENDNUMBER
assert(DETRENDNUMBER == 3,'COMPASS:PcaMeanDetrend','Expected GIFT detrend setting 3.');

rows = cell(numel(catalog),9);
FrameCounts = table();
for k = 1:numel(catalog)
    cfg = catalog(k);
    sourceDirectory = fullfile(pcaRoot,cfg.PCAArchiveFolder);
    prefix = extractBefore(string(cfg.AggregateTemporalFile),"_agg__timecourses");
    [~,prefix] = fileparts(prefix);
    parameterFile = fullfile(cfg.BaseDir,prefix+"_ica_parameter_info.mat");
    metadata = load(parameterFile,'sesInfo');
    ses = metadata.sesInfo;
    trim = cfg.InitialFramesToExclude;
    lengths = double(ses.diffTimePoints(:));
    nSubjects = double(ses.numOfSub);
    nComponents = double(cfg.ExpectedNComponents);
    nPC = double(ses.reduction(2).numOfPCBeforeCAT);
    assert(ses.numReductionSteps==2 && ses.numOfSess==1 && ses.numComp==nComponents && ...
        ses.scaleType==2 && numel(lengths)==nSubjects && all(lengths-trim>=20) && ...
        ses.reduction(2).numOfGroupsAfterCAT==1 && ...
        ses.reduction(2).numOfPrevGroupsInEachNewGroupAfterCAT==nSubjects, ...
        'Unexpected GIFT reduction layout or calibration for %s.',cfg.ResultsPrefix);
    stem = string(ses.data_reduction_mat_file);
    assert(stem==prefix+"_pca_r",'Unexpected PCA filename stem for %s.',cfg.ResultsPrefix);
    pca1 = fullfile(sourceDirectory,stem+"1-"+string(1:nSubjects)+".mat");
    assert(all(isfile(pca1)),'Missing indexed PCA1 file(s) for %s.',cfg.ResultsPrefix);

    archiveMixingFile = fullfile(sourceDirectory,prefix+"_agg__timecourses_ica_.nii");
    mixing = double(load_IC_temporal_maps(char(archiveMixingFile)));
    localMixing = double(load_IC_temporal_maps(cfg.AggregateTemporalFile));
    assert(isequal(mixing,localMixing) && isequal(size(mixing),[nComponents nComponents]) && ...
        all(isfinite(mixing),'all'),'The archived and local ICA runs differ for %s.',cfg.ResultsPrefix);
    pca2 = load(fullfile(sourceDirectory,stem+"2-1.mat"),'dewhiteM','pcasig');
    assert(isequal(size(pca2.dewhiteM),[nSubjects*nPC,nComponents]), ...
        'Invalid PCA2 dewhitening dimensions for %s.',cfg.ResultsPrefix);

    % Verify that the loaded mixing and spatial maps reconstruct the paired PCA2 scores.
    maps = load_IC_spatial_maps(cfg.ic_file);
    maps = reshape(maps,[],nComponents);
    maskRows = double(ses.mask_ind(:));
    sample = unique(round(linspace(1,numel(maskRows),2048)));
    if size(pca2.pcasig,1)==numel(maskRows)
        pcaRows = sample;
    else
        assert(size(pca2.pcasig,1)==size(maps,1),'Unexpected PCA2 spatial grid.');
        pcaRows = maskRows(sample);
    end
    reference = double(pca2.pcasig(pcaRows,:)).';
    reconstructed = mixing*double(maps(maskRows(sample),:)).';
    assert(norm(reconstructed-reference,'fro')/norm(reference,'fro')<1e-6, ...
        'Saved ICA maps do not reconstruct the paired PCA2 scores for %s.',cfg.ResultsPrefix);

    subjectScores = double(pca2.dewhiteM)*mixing;
    [uniqueLengths,firstOfLength,lengthIndex] = unique(lengths);
    bases = arrayfun(@(n) gift_calibration_basis(n-trim),uniqueLengths,UniformOutput=false);
    sampleSubjects = unique([1; firstOfLength; ceil(nSubjects/2); nSubjects]);
    nFrames = max(lengths)-trim;
    sums = zeros(nFrames,nComponents);
    counts = zeros(nFrames,1);
    for participant = 1:nSubjects
        first = load(pca1(participant),'dewhiteM');
        assert(isequal(size(first.dewhiteM),[lengths(participant),nPC]), ...
            'Invalid PCA1 dimensions for %s participant %d.',cfg.ResultsPrefix,participant);
        block = (participant-1)*nPC+(1:nPC);
        timecourse = double(first.dewhiteM)*subjectScores(block,:);
        timecourse = timecourse(trim+1:end,:);
        basis = bases{lengthIndex(participant)};
        residual = timecourse-basis*(basis.'*timecourse);
        calibrated = residual./std(residual,0,1);
        assert(all(isfinite(calibrated),'all'), ...
            'Invalid calibrated timecourse for %s participant %d.',cfg.ResultsPrefix,participant);
        if ismember(participant,sampleSubjects)
            check = icatb_convertToZScores(timecourse.').';
            assert(max(abs(calibrated-check),[],'all')<1e-8,'GIFT calibration mismatch.');
        end
        frames = 1:size(calibrated,1);
        sums(frames,:) = sums(frames,:)+calibrated;
        counts(frames) = counts(frames)+1;
    end
    frames = (1:nFrames).';
    assert(isequal(counts,sum(lengths.' >= frames+trim,2)));
    meanTimecourse = sums./counts;
    [~,name,ext] = fileparts(cfg.ic_temporal_file);
    stagedFile = fullfile(temporaryDirectory,string(name)+ext);
    V = icatb_spm_vol(char(archiveMixingFile));
    V = V(1);
    V.fname = char(stagedFile);
    V.dim = [nFrames,nComponents,1];
    V.n = [1,1];
    V.dt = [16,0];
    V.pinfo = [1;0;0];
    V.descrip = char(prefix+" PCA back-projected framewise mean");
    icatb_write_vol(V,meanTimecourse);
    assert(isequal(double(load_IC_temporal_maps(char(stagedFile))), ...
        double(single(meanTimecourse))),'Float32 temporal input round trip failed.');
    rows(k,:) = {string(cfg.ResultsPrefix),trim,trim*cfg.TR,nSubjects,nFrames, ...
        string(COMPASS_sha256_file(stagedFile)),string(cfg.ic_temporal_file),min(counts),max(counts)};
    FrameCounts = [FrameCounts;table(repmat(string(cfg.ResultsPrefix),nFrames,1), ...
        frames,frames+trim,counts,VariableNames= ...
        ["Run","RetainedFrame","OriginalFrame","ContributingParticipants"])];
    fprintf('%s verified: %d frames with %d to %d participants per frame.\n', ...
        cfg.ResultsPrefix,nFrames,min(counts),max(counts));
end
Manifest = cell2table(rows,VariableNames=["Run","AdditionalFramesExcluded", ...
    "AdditionalSecondsExcluded","Participants","Frames","SHA256","File", ...
    "MinimumParticipants","MaximumParticipants"]);
for file = destinations
    [~,name,ext] = fileparts(file);
    movefile(fullfile(temporaryDirectory,name+ext),file,'f');
end
rmdir(temporaryDirectory);
if isempty(options.RunKeys)
    inputRoot = fileparts(env.TimecourseRoot);
    writetable(Manifest,fullfile(inputRoot,"timecourse_manifest.csv"));
    writetable(FrameCounts,fullfile(inputRoot,"frame_participant_counts.csv"));
end
end

function Q = gift_calibration_basis(n)
phase2 = (0:(2*pi/(n-1)):2*pi).';
phase4 = (0:(4*pi/(n-1)):4*pi).';
ramp = detrend(icatb_unitRamp((1:n).'),0);
design = [detrend(sin(phase4),0),detrend(cos(phase4),0), ...
    detrend(sin(phase2),0),detrend(cos(phase2),0),ramp,ones(n,1)];
[Q,~] = qr(design,0);
end
