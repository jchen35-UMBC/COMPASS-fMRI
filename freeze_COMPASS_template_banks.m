function Frozen = freeze_COMPASS_template_banks(COMPASS,Catalog,C)
%FREEZE_COMPASS_TEMPLATE_BANKS Freeze source selection and write prior banks.
%
% This function intentionally does not accept or inspect BSNIP2 component
% maps.  Its only data-dependent selection decisions use the GSP ERBM
% source result, so target performance cannot leak into template selection.

arguments
    COMPASS (1,1) struct
    Catalog struct
    C (1,1) struct
end

sourceKey = char(C.SourceRun);
if ~isfield(COMPASS,sourceKey)
    error('COMPASS:MissingTemplateSource','Missing source run %s.',C.SourceRun);
end
R = COMPASS.(sourceKey);
R = ensure_expanded_assignment(R);
sourceCatalog = find_catalog_entry(Catalog,C.SourceRun);

requiredFiles = [string(sourceCatalog.ic_file),C.NeuromarkNifti, ...
    C.NeuromarkMembership];
for k = 1:numel(requiredFiles)
    if ~isfile(requiredFiles(k))
        error('COMPASS:MissingTemplateUtilityInput', ...
            'Required file does not exist: %s',requiredFiles(k));
    end
end
if ~isfolder(C.OutputRoot),mkdir(C.OutputRoot);end
if ~isfolder(C.BankDirectory),mkdir(C.BankDirectory);end

manifestFile = fullfile(C.OutputRoot,'COMPASS_template_bank_freeze.mat');
sourceHash = COMPASS_sha256_file(string(sourceCatalog.ic_file));
neuromarkHash = COMPASS_sha256_file(C.NeuromarkNifti);

current = build_current_freeze(R,sourceCatalog,C,sourceHash,neuromarkHash);
if isfile(manifestFile) && ~C.ForceOverwriteFrozenManifest
    loaded = load(manifestFile,'Frozen');
    if ~isfield(loaded,'Frozen')
        error('COMPASS:InvalidTemplateFreeze', ...
            'Freeze file does not contain Frozen: %s',manifestFile);
    end
    Frozen = loaded.Frozen;
    assert_frozen_selection_unchanged(Frozen,current,C);
    verify_frozen_bank_files(Frozen);
    fprintf('Loaded frozen COMPASS template selection: %s\n',manifestFile);
    return;
end

Frozen = current;
Frozen.ManifestFile = string(manifestFile);
Frozen.CreatedUTC = string(datetime('now','TimeZone','UTC', ...
    'Format','yyyy-MM-dd''T''HH:mm:ssXXX'));

[Frozen.BankTable,Frozen.BankComponentAudit] = write_all_banks(R,Frozen,C);
save(manifestFile,'Frozen','-v7.3');
writetable(Frozen.ComponentManifest,fullfile( ...
    C.OutputRoot,'component_selection_manifest.csv'));
writetable(Frozen.BankTable,fullfile( ...
    C.OutputRoot,'template_bank_manifest.csv'));
writetable(Frozen.BankComponentAudit,fullfile( ...
    C.OutputRoot,'template_bank_component_audit.csv'));
fprintf('FROZEN before target evaluation: %d selected, %d not retained.\n', ...
    numel(Frozen.SelectedIDs),numel(Frozen.NotRetainedIDs));
fprintf('Saved immutable manifest: %s\n',manifestFile);
end

function F = build_current_freeze(R,sourceCatalog,C,sourceHash,neuromarkHash)
A = R.FunctionalDomainAssignment;
W = A.WideTable;
P = R.ComponentPriorityTable;
nComponents = size(R.ic_data,4);
if height(W) ~= nComponents || height(P) ~= nComponents
    error('COMPASS:TemplateManifestSizeMismatch', ...
        'Source tables do not contain exactly one row per source component.');
end

[okW,rowW] = ismember((1:nComponents)',double(W.IC));
[okP,rowP] = ismember((1:nComponents)',double(P.IC));
if ~all(okW) || ~all(okP)
    error('COMPASS:TemplateManifestIDMismatch', ...
        'Source tables do not cover component IDs 1 through %d.',nComponents);
end
W = W(rowW,:);
P = P(rowP,:);

selected = logical(W.DomainKeepAny);
notRetained = ~selected;
priority = string(P.PriorityClass);
if ~any(selected) || ~any(notRetained)
    error('COMPASS:DegenerateTemplateSelection', ...
        'Selected and not-retained sets must both be nonempty.');
end

IC = (1:nComponents)';
SelectionStatus = repmat("NotRetained",nComponents,1);
SelectionStatus(selected) = "SelectedExpanded";
IsSelectedExpanded = selected;
IsNotRetained = notRetained;
PriorityClass = priority;
TissueTier = double(P.TissueTier);
SpatialTier = double(P.SpatialTier);
TemporalTier = double(P.TemporalTier);
CandidateTrack = get_string_column(P,'CandidateTrack',nComponents);
PassedDomains = string(W.PassedDomains);
ExpandedDomains = string(W.IncludedDomains);
NumPassedDomains = double(W.NumPassedDomains);
NumExpandedDomains = double(W.NumIncludedDomains);

ComponentManifest = table(IC,SelectionStatus,IsSelectedExpanded, ...
    IsNotRetained, ...
    PriorityClass,CandidateTrack,TissueTier,SpatialTier,TemporalTier, ...
    PassedDomains,ExpandedDomains, ...
    NumPassedDomains,NumExpandedDomains);

F = struct();
F.SchemaVersion = C.SchemaVersion;
F.SourceRun = C.SourceRun;
F.AnalysisSetMode = "expanded";
F.SourceNiftiFile = string(sourceCatalog.ic_file);
F.SourceNiftiSHA256 = sourceHash;
F.NeuromarkNiftiFile = C.NeuromarkNifti;
F.NeuromarkNiftiSHA256 = neuromarkHash;
F.NeuromarkMembershipFile = C.NeuromarkMembership;
F.NeuromarkMembershipSHA256 = COMPASS_sha256_file(C.NeuromarkMembership);
F.ReferenceConfig = make_COMPASS_reference_config();
F.Configuration = C;
F.SelectedIDs = find(selected)';
F.NotRetainedIDs = find(notRetained)';
F.ComponentManifest = ComponentManifest;
end

function R = ensure_expanded_assignment(R)
opts = make_COMPASS_reference_config();
domainOpts = opts.Domain;
domainOpts.verbose = false;
[R,~] = assign_COMPASS_functional_domains(R,domainOpts);
end

function entry = find_catalog_entry(Catalog,runKey)
keys = string({Catalog.ResultsPrefix});
idx = find(keys == runKey,1);
if isempty(idx)
    error('COMPASS:MissingCatalogRun','Catalog lacks %s.',runKey);
end
entry = Catalog(idx);
end

function values = get_string_column(T,name,n)
if ismember(name,T.Properties.VariableNames)
    values = string(T.(name));
else
    values = repmat("",n,1);
end
end

function [BankTable,Audit] = write_all_banks(R,F,C)
referenceFile = string(F.SourceNiftiFile);
sourceMask = logical(squeeze(R.func_mask));
bankSpecs = { ...
    "COMPASS_Selected",F.SelectedIDs,"Expanded COMPASS candidates"; ...
    "COMPASS_NotRetained",F.NotRetainedIDs,"Expanded-policy complement"};

bankRows = cell(size(bankSpecs,1)+1,9);
auditParts = cell(size(bankSpecs,1)+1,1);
for b = 1:size(bankSpecs,1)
    name = string(bankSpecs{b,1});
    ids = double(bankSpecs{b,2});
    description = string(bankSpecs{b,3});
    [data,flips,skewBefore] = orient_source_components( ...
        R.ic_data,sourceMask,ids);
    file = fullfile(C.BankDirectory,name+"_"+numel(ids)+".nii");
    write_bank_file(data,file,referenceFile,C.ForceOverwriteFrozenManifest);
    hash = COMPASS_sha256_file(file);
    M = F.ComponentManifest(ids,:);
    auditParts{b} = table(repmat(name,numel(ids),1),(1:numel(ids))', ...
        ids(:),flips(:),skewBefore(:),M.PriorityClass,M.TissueTier, ...
        M.SpatialTier,M.TemporalTier,M.ExpandedDomains,M.PassedDomains, ...
        'VariableNames',{'Bank','BankIndex','SourceIC','SignFlipped', ...
        'SpatialSkewnessBeforeFlip','PriorityClass','TissueTier', ...
        'SpatialTier','TemporalTier','ExpandedDomains','PassedDomains'});
    labelFile = fullfile(C.BankDirectory,name+"_"+numel(ids)+".txt");
    write_COMPASS_bank_labels(auditParts{b},labelFile, ...
        C.ForceOverwriteFrozenManifest);
    bankRows(b,:) = {name,string(file),string(labelFile),numel(ids), ...
        "GSP_ERBM",description,join(string(ids),","),hash, ...
        COMPASS_sha256_file(labelFile)};
end

neuromarkFile = fullfile(C.BankDirectory,'Neuromark_53.nii');
copy_or_verify_neuromark(C.NeuromarkNifti,neuromarkFile, ...
    C.ForceOverwriteFrozenManifest);
N = load_Neuromark_reference(string(neuromarkFile), ...
    C.NeuromarkMembership,referenceFile,struct());
neuromarkLabelFile = fullfile(C.BankDirectory,'Neuromark_53.txt');
copy_or_verify_text(C.NeuromarkMembership,neuromarkLabelFile, ...
    C.ForceOverwriteFrozenManifest);
bankRows(end,:) = {"Neuromark",string(neuromarkFile), ...
    string(neuromarkLabelFile),N.NumComponents,"Neuromark", ...
    "Established external benchmark",join(string(1:N.NumComponents),","), ...
    COMPASS_sha256_file(neuromarkFile),COMPASS_sha256_file(neuromarkLabelFile)};
auditParts{end} = table(repmat("Neuromark",N.NumComponents,1), ...
    (1:N.NumComponents)',(1:N.NumComponents)',false(N.NumComponents,1), ...
    nan(N.NumComponents,1),repmat("Benchmark",N.NumComponents,1), ...
    nan(N.NumComponents,1),nan(N.NumComponents,1),nan(N.NumComponents,1), ...
    string(N.MembershipTable.Domain),string(N.MembershipTable.Domain), ...
    'VariableNames',auditParts{1}.Properties.VariableNames);

BankTable = cell2table(bankRows,'VariableNames',{'Bank','File','LabelFile', ...
    'NumComponents','Source','Description','SourceComponentIDs','SHA256', ...
    'LabelSHA256'});
Audit = vertcat(auditParts{:});
end

function [data,flips,skewBefore] = orient_source_components(source,mask,ids)
data = single(source(:,:,:,ids));
flips = false(numel(ids),1);
skewBefore = nan(numel(ids),1);
for k = 1:numel(ids)
    volume = double(data(:,:,:,k));
    values = volume(mask & isfinite(volume));
    values = values-mean(values);
    sd = std(values,0);
    if ~isfinite(sd) || sd <= eps
        error('COMPASS:ZeroVarianceTemplate', ...
            'Source IC %d has zero or invalid variance.',ids(k));
    end
    z = values./sd;
    skewBefore(k) = mean(z.^3);
    if skewBefore(k) < 0
        data(:,:,:,k) = -data(:,:,:,k);
        flips(k) = true;
    end
end
end

function write_bank_file(data,file,referenceFile,force)
if isfile(file) && ~force
    existing = niftiread(file);
    if isequal(size(existing),size(data)) && ...
            max(abs(double(existing(:))-double(data(:)))) <= 1e-5
        return;
    end
    error('COMPASS:FrozenBankConflict', ...
        'Existing bank differs from requested frozen bank: %s',file);
end
write_COMPASS_nifti_strict(data,string(file),referenceFile, ...
    ForceOverwrite=logical(force),VerifyRoundTrip=true);
end

function copy_or_verify_neuromark(source,destination,force)
if isfile(destination) && ~force
    if COMPASS_sha256_file(source) == COMPASS_sha256_file(destination)
        return;
    end
    error('COMPASS:FrozenBankConflict', ...
        'Existing NeuroMark bank differs from source: %s',destination);
end
if isfile(destination),delete(destination);end
[ok,message] = copyfile(source,destination);
if ~ok,error('COMPASS:NeuromarkCopyFailed','%s',message);end
end

function copy_or_verify_text(source,destination,force)
if isfile(destination) && ~force
    if COMPASS_sha256_file(source) == COMPASS_sha256_file(destination)
        return;
    end
    error('COMPASS:FrozenLabelConflict', ...
        'Existing NeuroMark label file differs from source: %s',destination);
end
if isfile(destination),delete(destination);end
[ok,message] = copyfile(source,destination);
if ~ok,error('COMPASS:NeuromarkLabelCopyFailed','%s',message);end
end

function assert_frozen_selection_unchanged(F,current,C)
checks = { ...
    string(F.SchemaVersion)==string(C.SchemaVersion),"schema version"; ...
    string(F.SourceNiftiSHA256)==string(current.SourceNiftiSHA256),"source hash"; ...
    string(F.NeuromarkNiftiSHA256)==string(current.NeuromarkNiftiSHA256),"NeuroMark hash"; ...
    isequal(double(F.SelectedIDs),double(current.SelectedIDs)),"selected IDs"; ...
    isequal(double(F.NotRetainedIDs),double(current.NotRetainedIDs)),"not-retained IDs"};
for k = 1:size(checks,1)
    if ~checks{k,1}
        error('COMPASS:FrozenTemplateSelectionChanged', ...
            ['Current %s differs from the frozen manifest. Do not silently ' ...
             'change the study after examining target results.'],checks{k,2});
    end
end
end

function verify_frozen_bank_files(F)
for k = 1:height(F.BankTable)
    file = string(F.BankTable.File(k));
    if ~isfile(file)
        error('COMPASS:FrozenBankMissing','Frozen bank is missing: %s',file);
    end
    actual = COMPASS_sha256_file(file);
    if actual ~= string(F.BankTable.SHA256(k))
        error('COMPASS:FrozenBankHashMismatch', ...
            'Frozen bank hash changed: %s',file);
    end
    labelFile = string(F.BankTable.LabelFile(k));
    if ~isfile(labelFile)
        error('COMPASS:FrozenBankLabelMissing', ...
            'Frozen bank label file is missing: %s',labelFile);
    end
    if COMPASS_sha256_file(labelFile) ~= string(F.BankTable.LabelSHA256(k))
        error('COMPASS:FrozenBankLabelHashMismatch', ...
            'Frozen bank label hash changed: %s',labelFile);
    end
end
end
