function Rep = compare_COMPASS_spatial_reproducibility(A,B,opts)
% Diagnostic one-to-one spatial matching; never changes COMPASS results.
arguments
 A struct; B struct
 opts (1,1) struct=struct
end
opts=option_defaults(opts,struct('CommonMask',[],'ComponentSet',"all", ...
 'MatchThreshold',0.40, ...
 'AllowGreedyFallback',false,'Verbose',true));
opts.ComponentSet=string(opts.ComponentSet);
if opts.ComponentSet~="all"
 error('COMPASS:InvalidComponentSet', ...
     'The reported reproducibility analysis uses all 100 components.');
end
check_result(A); check_result(B);
nameA=get_name(A,"A"); nameB=get_name(B,"B");
check_component_geometry(A,B,nameA,nameB);
ma=logical(squeeze(A.func_mask)); mb=logical(squeeze(B.func_mask));
if ~isequal(size(ma),size(mb)), error('COMPASS:MaskSizeMismatch','Run-mask dimensions differ.'); end
if isempty(opts.CommonMask)
 error('COMPASS:CommonMaskRequired', ...
     'The reported reproducibility analysis requires the six-run common mask.');
end
supplied=logical(squeeze(opts.CommonMask));
if ~isequal(size(ma),size(supplied)), error('COMPASS:CommonMaskSizeMismatch','Supplied common-mask dimensions differ.'); end
mask=supplied&ma&mb; maskMode="six-run-intersection";
if nnz(mask)<2, error('COMPASS:EmptyCommonMask','Common mask has fewer than two voxels.'); end
ia=(1:size(A.ic_data,4))'; idA=ia;
ib=(1:size(B.ic_data,4))'; idB=ib;
XA=zrows(component_matrix(A.ic_data,mask,ia)); XB=zrows(component_matrix(B.ic_data,mask,ib));
R=(XA*XB')/(size(XA,2)-1); R=max(-1,min(1,R)); AR=abs(R);
if exist('matchpairs','file')==2
 pairs=matchpairs(1-AR,2); method="Hungarian";
elseif opts.AllowGreedyFallback
 pairs=greedy_match(AR); method="greedy";
else
 error('COMPASS:MatchpairsUnavailable','matchpairs is required unless AllowGreedyFallback=true.');
end
lin=sub2ind(size(R),pairs(:,1),pairs(:,2)); sc=R(lin); ac=AR(lin); accepted=ac>=opts.MatchThreshold;
n=size(pairs,1);
T=table(repmat(nameA,n,1),idA(pairs(:,1)),repmat(nameB,n,1),idB(pairs(:,2)),sc,ac,accepted, ...
 'VariableNames',{'RunA','IC_A','RunB','IC_B','SignedSpatialCorr','AbsSpatialCorr','AcceptedMatch'});
T=attach_side(T,A,"A"); T=attach_side(T,B,"B"); T=add_agreement(T); T=sortrows(T,'AbsSpatialCorr','descend');
S=table(nameA,nameB,"all",maskMode,nnz(mask),numel(ia),numel(ib),n,sum(accepted), ...
 numel(ia)-sum(accepted),numel(ib)-sum(accepted), ...
 sum(accepted)/numel(ia),sum(accepted)/numel(ib), ...
 median(ac,'omitnan'),median(ac(accepted),'omitnan'),mean(accepted), ...
 'VariableNames',{'RunA','RunB','ComponentSet','MaskMode','CommonMaskVoxels','ComponentsA','ComponentsB', ...
 'AssignedPairs','AcceptedPairs','UnmatchedA','UnmatchedB','CoverageA','CoverageB', ...
 'MedianAssignedAbsCorr','MedianAcceptedAbsCorr', ...
 'AcceptedPairRate'});
% T was sorted above, so use its sorted AcceptedMatch column. The pre-sort
% variable named accepted no longer refers to the same row order.
acceptedSorted=logical(T.AcceptedMatch);
agreementSpecs={ ...
 "SamePriorityClass","ValidPriorityPair","SamePriorityClassRate","SamePriorityClassN"; ...
 "SameTissueTier","ValidTissueTierPair","SameTissueTierRate","SameTissueTierN"; ...
 "SameSpatialTier","ValidSpatialTierPair","SameSpatialTierRate","SameSpatialTierN"; ...
 "SameTemporalTier","ValidTemporalTierPair","SameTemporalTierRate","SameTemporalTierN"; ...
 "SameAnatomy","ValidAnatomyPair","SameAnatomyRate","SameAnatomyN"};
for k=1:size(agreementSpecs,1)
 valueName=agreementSpecs{k,1}; validName=agreementSpecs{k,2};
 rateName=agreementSpecs{k,3}; countName=agreementSpecs{k,4};
 if ismember(valueName,string(T.Properties.VariableNames)) && ...
         ismember(validName,string(T.Properties.VariableNames))
  valid=acceptedSorted & logical(T.(validName));
  S.(countName)=sum(valid);
  if any(valid)
   S.(rateName)=mean(double(T.(valueName)(valid)),'omitnan');
  else
   S.(rateName)=NaN;
  end
 end
end
Rep=struct('RunA',nameA,'RunB',nameB,'Options',opts,'MaskMode',maskMode,'CommonMask',mask, ...
 'ComponentIndicesA',ia,'ComponentIndicesB',ib,'ComponentIDsA',idA,'ComponentIDsB',idB, ...
 'SpatialCorrelation',R,'AbsSpatialCorrelation',AR,'LocalMatchPairs',pairs,'MatchTable',T, ...
 'MatchingMethod',method,'Summary',S);
if opts.Verbose, fprintf('\n%s vs %s [%s]\n',nameA,nameB,maskMode); disp(S); end
end

function check_result(R)
req={'ic_data','func_mask','ComponentPriorityTable'};
if ~all(isfield(R,req)), error('COMPASS:InvalidResult','Result lacks required fields.'); end
if ndims(R.ic_data)~=4||~isequal([size(R.ic_data,1),size(R.ic_data,2),size(R.ic_data,3)],size(squeeze(R.func_mask))), error('COMPASS:ICMaskSizeMismatch','IC data and mask dimensions differ.'); end
end
function n=get_name(R,fallback)
if isfield(R,'ResultsPrefix'), n=string(R.ResultsPrefix); elseif isfield(R,'name'), n=string(R.name); else, n=fallback; end
end
function check_component_geometry(A,B,nameA,nameB)
if ~isfield(A,'ComponentNiftiInfo')||~isfield(B,'ComponentNiftiInfo')
 error('COMPASS:MissingGeometry','%s or %s lacks ComponentNiftiInfo; world-space equality cannot be verified.',nameA,nameB);
end
ia=A.ComponentNiftiInfo; ib=B.ComponentNiftiInfo;
sameVoxel=max(abs(double(ia.PixelDimensions(1:3))-double(ib.PixelDimensions(1:3))))<1e-5;
sameAffine=max(abs(double(ia.Transform.T(:))-double(ib.Transform.T(:))))<1e-4;
if ~sameVoxel||~sameAffine, error('COMPASS:GeometryMismatch','%s and %s are not on the same voxel-to-world grid.',nameA,nameB); end
end
function X=component_matrix(data,mask,idx)
X=zeros(numel(idx),nnz(mask)); for k=1:numel(idx), v=data(:,:,:,idx(k)); X(k,:)=double(v(mask)); end
end
function X=zrows(X)
mu=mean(X,2,'omitnan'); sd=std(X,0,2,'omitnan'); sd(sd==0|~isfinite(sd))=1; X=(X-mu)./sd; X(~isfinite(X))=0;
end
function p=greedy_match(M)
[a,b]=size(M); ua=false(a,1); ub=false(b,1); p=zeros(min(a,b),2);
for k=1:size(p,1), Q=M; Q(ua,:)=-Inf; Q(:,ub)=-Inf; [~,q]=max(Q,[],'all','linear'); [i,j]=ind2sub(size(Q),q); p(k,:)=[i j]; ua(i)=true; ub(j)=true; end
end
function T=attach_side(T,R,side)
P=R.ComponentPriorityTable; ids=T.("IC_"+side); [ok,row]=ismember(ids,double(P.IC));
src=["PriorityClass","PriorityRank","TissueTier","SpatialTier","TemporalTier","DominantAnatomicalRegion"];
dst=["PriorityClass_","PriorityRank_","TissueTier_","SpatialTier_","TemporalTier_","Anatomy_"]+side;
for k=1:numel(src)
 if ~ismember(src(k),string(P.Properties.VariableNames)), continue; end
 x=P.(src(k));
 if isstring(x)||iscellstr(x)||iscategorical(x)||ischar(x), v=strings(numel(ids),1); v(ok)=string(x(row(ok))); else, v=nan(numel(ids),1); v(ok)=double(x(row(ok))); end
 T.(dst(k))=v;
end
end
function T=add_agreement(T)
if all(ismember({'PriorityClass_A','PriorityClass_B'},T.Properties.VariableNames))
 a=tier_letter(T.PriorityClass_A); b=tier_letter(T.PriorityClass_B);
 T.Tier_A=a; T.Tier_B=b;
 T.ValidPriorityPair=a~=""&b~="";
 T.SamePriorityClass=T.ValidPriorityPair&a==b;
end
for f=["TissueTier","SpatialTier","TemporalTier"]
 if all(ismember(f+["_A","_B"],string(T.Properties.VariableNames)))
  a=double(T.(f+"_A")); b=double(T.(f+"_B"));
  valid=isfinite(a)&isfinite(b);
  T.("Valid"+f+"Pair")=valid;
  T.("Same"+f)=valid&a==b;
 end
end
if all(ismember({'Anatomy_A','Anatomy_B'},T.Properties.VariableNames))
 a=strtrim(string(T.Anatomy_A)); b=strtrim(string(T.Anatomy_B));
 allowed=["Cortex","SubcorticalGray","Brainstem","Cerebellum","Ventricle","WhiteMatter"];
 T.ValidAnatomyPair=ismember(a,allowed)&ismember(b,allowed);
 T.SameAnatomy=T.ValidAnatomyPair&a==b;
end
end
function l=tier_letter(c), c=upper(strtrim(string(c))); l=extractBefore(c+"_",2); l(~ismember(l,["A","B","C","D","E"]))=""; end
function opts=option_defaults(opts,defaults)
names=fieldnames(defaults);
for k=1:numel(names), if ~isfield(opts,names{k}), opts.(names{k})=defaults.(names{k}); end, end
end
