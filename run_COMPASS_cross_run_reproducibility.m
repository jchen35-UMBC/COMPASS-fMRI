function Out = run_COMPASS_cross_run_reproducibility(COMPASS,opts)
%RUN_COMPASS_CROSS_RUN_REPRODUCIBILITY Run the reported spatial comparisons.
% Components are matched in the six-run functional-mask intersection. The
% reported comparison set contains the three within-dataset ERBM--Infomax
% pairs and the six within-algorithm across-dataset pairs.
arguments
 COMPASS struct
 opts (1,1) struct=struct
end
opts=option_defaults(opts,struct( ...
 'MatchThreshold',0.40,'AllowGreedyFallback',false, ...
 'PrintReport',true,'SaveDirectory',""));
opts.SaveDirectory=string(opts.SaveDirectory);
runs=["GSP_ERBM","GSP_InfoMax","BSNIP2_ERBM","BSNIP2_InfoMax","HCP_ERBM","HCP_InfoMax"];
missing=runs(~isfield(COMPASS,cellstr(runs)));
if ~isempty(missing), error('COMPASS:MissingRuns','Missing runs: %s',strjoin(missing,', ')); end

firstMask=logical(squeeze(COMPASS.(runs(1)).func_mask)); globalMask=true(size(firstMask));
for r=runs
 m=logical(squeeze(COMPASS.(r).func_mask));
 if ~isequal(size(m),size(globalMask)), error('COMPASS:MaskSizeMismatch','All six masks must share a voxel grid.'); end
 globalMask=globalMask&m;
end
if nnz(globalMask)<2, error('COMPASS:EmptySixRunMask','Six-run mask has fewer than two voxels.'); end

pairIndex=nchoosek(1:numel(runs),2);
keepPair=false(size(pairIndex,1),1);
for p=1:size(pairIndex,1)
    [datasetA,algorithmA]=split_run(runs(pairIndex(p,1)));
    [datasetB,algorithmB]=split_run(runs(pairIndex(p,2)));
    keepPair(p)=datasetA==datasetB || algorithmA==algorithmB;
end
pairIndex=pairIndex(keepPair,:);

comparisons=struct;
summaryParts=cell(size(pairIndex,1),1);
for p=1:size(pairIndex,1)
    a=runs(pairIndex(p,1));
    b=runs(pairIndex(p,2));
    pairOpts=struct( ...
        'ComponentSet',"all", ...
        'MatchThreshold',opts.MatchThreshold, ...
        'AllowGreedyFallback',opts.AllowGreedyFallback, ...
        'Verbose',false, ...
        'CommonMask',globalMask);
    rep=compare_COMPASS_spatial_reproducibility( ...
        COMPASS.(a),COMPASS.(b),pairOpts);
    key=matlab.lang.makeValidName("six-run__all__"+a+"__vs__"+b);
    comparisons.(key)=rep;
    row=rep.Summary;
    [datasetA,algorithmA]=split_run(a);
    [datasetB,algorithmB]=split_run(b);
    row.DatasetA=datasetA;
    row.AlgorithmA=algorithmA;
    row.DatasetB=datasetB;
    row.AlgorithmB=algorithmB;
    if datasetA==datasetB
        row.Relation="within-dataset / across-algorithm";
    else
        row.Relation="within-algorithm / across-dataset";
    end
    summaryParts{p}=row;
end
PairSummary=vertcat(summaryParts{:});

M=nan(numel(runs));
M(1:numel(runs)+1:end)=1;
for q=1:height(PairSummary)
    i=find(runs==PairSummary.RunA(q));
    j=find(runs==PairSummary.RunB(q));
    M(i,j)=PairSummary.MedianAssignedAbsCorr(q);
    M(j,i)=M(i,j);
end
Matrices=struct();
Matrices.six_run__all=array2table(M, ...
    'VariableNames',cellstr(runs),'RowNames',cellstr(runs));
Out=struct('RunOrder',runs,'SixRunCommonMask',globalMask,'SixRunCommonMaskVoxels',nnz(globalMask), ...
 'PairSummary',PairSummary,'Comparisons',comparisons,'Matrices',Matrices,'Options',opts);

if opts.PrintReport
 fprintf('\nSIX-RUN COMPASS SPATIAL REPRODUCIBILITY\nSix-run common-mask voxels: %d\n',nnz(globalMask));
 cols={'RunA','RunB','ComponentSet','MaskMode','CommonMaskVoxels', ...
  'ComponentsA','ComponentsB','AcceptedPairs','UnmatchedA','UnmatchedB', ...
  'CoverageA','CoverageB','MedianAssignedAbsCorr','AcceptedPairRate', ...
  'SamePriorityClassRate','SameTissueTierRate','SameSpatialTierRate', ...
  'SameTemporalTierRate','SameAnatomyRate'};
 cols=cols(ismember(cols,PairSummary.Properties.VariableNames)); disp(PairSummary(:,cols));
 fprintf('Matrix fields (median assigned |r|): %s\n',strjoin(string(fieldnames(Matrices)),', '));
end
if strlength(opts.SaveDirectory)>0
 if ~isfolder(opts.SaveDirectory), mkdir(opts.SaveDirectory); end
 save(fullfile(opts.SaveDirectory,'COMPASS_cross_run_reproducibility.mat'),'Out','-v7.3');
 writetable(PairSummary,fullfile(opts.SaveDirectory,'COMPASS_cross_run_pair_summary.csv'));
end
end

function [dataset,algorithm]=split_run(runName)
parts=split(runName,"_"); dataset=parts(1); algorithm=strjoin(parts(2:end),"_");
end
function opts=option_defaults(opts,defaults)
names=fieldnames(defaults);
for k=1:numel(names), if ~isfield(opts,names{k}), opts.(names{k})=defaults.(names{k}); end, end
end
