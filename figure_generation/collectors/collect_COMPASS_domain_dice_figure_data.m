function Data = collect_COMPASS_domain_dice_figure_data(options)
%COLLECT_COMPASS_DOMAIN_DICE_FIGURE_DATA Read merged-domain Dice results.
% The function reads the canonical saved internal COMPASS and external
% NeuroMark coverage analyses. It does not rebuild component maps, rerun
% domain assignment, or alter any saved scientific result.

arguments
    options.InternalCoverageFile (1,1) string = ""
    options.NeuromarkCoverageFile (1,1) string = ""
end

paths = make_COMPASS_analysis_paths();
if strlength(options.InternalCoverageFile) == 0
    options.InternalCoverageFile = fullfile(paths.DomainCoverage, ...
        "COMPASS_domain_coverage_reproducibility.mat");
end
if strlength(options.NeuromarkCoverageFile) == 0
    options.NeuromarkCoverageFile = fullfile(paths.NeuromarkCoverage, ...
        "COMPASS_Neuromark_domain_coverage.mat");
end
assert_saved_file(options.InternalCoverageFile,"internal domain coverage");
assert_saved_file(options.NeuromarkCoverageFile,"NeuroMark domain coverage");

internalLoaded = load(options.InternalCoverageFile,'Out');
neuromarkLoaded = load(options.NeuromarkCoverageFile,'Out');
Internal = validate_internal_output(internalLoaded);
Neuromark = validate_neuromark_output(neuromarkLoaded);
validate_compatible_analyses(Internal,Neuromark);

domainOrder = string(Internal.Options.DomainOrder(:));
domainAbbrev = string(Internal.Options.DomainAbbrev(:));
if ~isequal(domainOrder,string(Neuromark.Options.DomainOrder(:))) || ...
        ~isequal(domainAbbrev,string(Neuromark.Options.DomainAbbrev(:)))
    error('COMPASS:DomainDiceFigureDomainMismatch', ...
        'Internal and NeuroMark analyses do not use the same domains.');
end

internalSpecs = internal_comparison_specification();
[internalLong,internalMatrix] = assemble_internal_data( ...
    Internal.DomainComparisonTable,internalSpecs,domainOrder);

externalSpecs = external_comparison_specification();
[externalLong,externalMatrix] = assemble_external_data( ...
    Neuromark.DomainComparisonTable,externalSpecs,domainOrder);

internalMedians = column_medians(internalMatrix);
externalMedians = column_medians(externalMatrix);
ColumnSummary = [ ...
    make_column_summary("Internal COMPASS",internalSpecs, ...
        internalMatrix,internalMedians); ...
    make_column_summary("COMPASS versus NeuroMark",externalSpecs, ...
        externalMatrix,externalMedians)];

MaskAudit = table( ...
    nnz(Internal.SixRunCommonMask),nnz(Neuromark.AnalysisMask), ...
    nnz(Internal.SixRunCommonMask & ~Neuromark.AnalysisMask), ...
    isequal(Internal.SixRunCommonMask,Neuromark.AnalysisMask), ...
    'VariableNames',{'InternalMaskVoxels','NeuromarkMaskVoxels', ...
    'InternalVoxelsExcludedByNeuromarkSupport','MasksExactlyEqual'});

Data = struct();
Data.GeneratedAt = datetime('now','TimeZone','local');
Data.InternalCoverageFile = options.InternalCoverageFile;
Data.NeuromarkCoverageFile = options.NeuromarkCoverageFile;
Data.AnalysisMaskVoxels = nnz(Internal.SixRunCommonMask);
Data.MasksExactlyEqual = true;
Data.MaskAudit = MaskAudit;
Data.DomainOrder = domainOrder;
Data.DomainAbbrev = domainAbbrev;
Data.Internal = struct( ...
    'Specification',internalSpecs, ...
    'LongTable',internalLong, ...
    'DiceMatrix',internalMatrix, ...
    'MedianDice',internalMedians);
Data.Neuromark = struct( ...
    'Specification',externalSpecs, ...
    'LongTable',externalLong, ...
    'DiceMatrix',externalMatrix, ...
    'MedianDice',externalMedians);
Data.ColumnSummary = ColumnSummary;
Data.SourceInternalPairSummary = Internal.PairSummary;
Data.SourceNeuromarkRunSummary = Neuromark.RunSummary;
end

function assert_saved_file(file,label)
if ~isfile(file)
    error('COMPASS:MissingDomainDiceFigureInput', ...
        'Saved %s result was not found: %s',label,file);
end
end

function Out = validate_internal_output(loaded)
if ~isfield(loaded,'Out') || ~isstruct(loaded.Out)
    error('COMPASS:InvalidInternalDomainCoverage', ...
        'Internal coverage MAT file does not contain struct Out.');
end
Out = loaded.Out;
required = {'Options','SixRunCommonMask','CoverageByRun', ...
    'DomainComparisonTable','PairSummary'};
assert_fields(Out,required,'internal domain coverage');
if ~istable(Out.DomainComparisonTable) || ~istable(Out.PairSummary)
    error('COMPASS:InvalidInternalDomainCoverage', ...
        'Internal coverage tables are unavailable.');
end
end

function Out = validate_neuromark_output(loaded)
if ~isfield(loaded,'Out') || ~isstruct(loaded.Out)
    error('COMPASS:InvalidNeuromarkDomainCoverage', ...
        'NeuroMark coverage MAT file does not contain struct Out.');
end
Out = loaded.Out;
required = {'Options','AnalysisMask','SixRunCommonMask','CoverageByRun', ...
    'DomainComparisonTable','RunSummary','MaskAudit'};
assert_fields(Out,required,'NeuroMark domain coverage');
if ~istable(Out.DomainComparisonTable) || ~istable(Out.RunSummary)
    error('COMPASS:InvalidNeuromarkDomainCoverage', ...
        'NeuroMark coverage tables are unavailable.');
end
end

function assert_fields(S,fields,label)
missing = string(fields(~isfield(S,fields)));
if ~isempty(missing)
    error('COMPASS:IncompleteDomainDiceFigureInput', ...
        '%s output lacks fields: %s',label,strjoin(missing,', '));
end
end

function validate_compatible_analyses(Internal,Neuromark)
validate_option(Internal.Options,'AnalysisSetMode',"expanded",'internal');
validate_option(Internal.Options,'MergeMethod',"union",'internal');
validate_option(Internal.Options,'MaskMode', ...
    "six-run-intersection",'internal');
validate_option(Neuromark.Options,'AnalysisSetMode',"expanded",'NeuroMark');
validate_option(Neuromark.Options,'MergeMethod',"union",'NeuroMark');
validate_option(Neuromark.Options,'ReferenceSupportMode', ...
    "any-nonzero",'NeuroMark');
validate_threshold(Internal.Options,'internal');
validate_threshold(Neuromark.Options,'NeuroMark');

if ~isequal(Internal.SixRunCommonMask,Neuromark.AnalysisMask)
    error('COMPASS:DomainDiceFigureMaskMismatch', ...
        ['This combined figure requires an identical effective mask. ' ...
        'The saved internal and NeuroMark analysis masks differ.']);
end

runOrder = string(Internal.RunOrder(:));
if ~isequal(runOrder,string(Neuromark.RunOrder(:)))
    error('COMPASS:DomainDiceFigureRunOrderMismatch', ...
        'Internal and NeuroMark analyses use different run orders.');
end
for k = 1:numel(runOrder)
    key = char(runOrder(k));
    if ~isfield(Internal.CoverageByRun,key) || ...
            ~isfield(Neuromark.CoverageByRun,key)
        error('COMPASS:DomainDiceFigureMissingRun', ...
            'Coverage maps are missing for %s.',key);
    end
    internalSupport = Internal.CoverageByRun.(key).MergedSupport;
    neuromarkSupport = Neuromark.CoverageByRun.(key).MergedSupport;
    if ~isequal(internalSupport,neuromarkSupport)
        error('COMPASS:DomainDiceFigureCoverageMismatch', ...
            ['Merged COMPASS maps for %s differ between the saved ' ...
            'internal and NeuroMark analyses.'],key);
    end
end
end

function validate_option(options,field,expected,label)
if ~isfield(options,field) || string(options.(field)) ~= expected
    error('COMPASS:UnexpectedDomainDiceFigureOptions', ...
        'Expected %s %s=%s.',label,field,expected);
end
end

function validate_threshold(options,label)
if ~isfield(options,'ZThreshold') || ...
        abs(double(options.ZThreshold)-1.96) > 1e-12 || ...
        ~isfield(options,'ZThresholdOperator') || ...
        string(options.ZThresholdOperator) ~= ">"
    error('COMPASS:UnexpectedDomainDiceFigureThreshold', ...
        'Expected %s component activity to use abs(z) > 1.96.',label);
end
end

function Specs = internal_comparison_specification()
runA = ["GSP_ERBM";"BSNIP2_ERBM";"HCP_ERBM"; ...
    "GSP_ERBM";"GSP_ERBM";"BSNIP2_ERBM"; ...
    "GSP_InfoMax";"GSP_InfoMax";"BSNIP2_InfoMax"];
runB = ["GSP_InfoMax";"BSNIP2_InfoMax";"HCP_InfoMax"; ...
    "BSNIP2_ERBM";"HCP_ERBM";"HCP_ERBM"; ...
    "BSNIP2_InfoMax";"HCP_InfoMax";"HCP_InfoMax"];
group = [repmat("Within dataset",3,1);repmat("ERBM",3,1); ...
    repmat("InfoMax",3,1)];
displayLabel = ["GSP";"BSNIP2";"HCP"; ...
    "GSP-BSNIP2";"GSP-HCP";"BSNIP2-HCP"; ...
    "GSP-BSNIP2";"GSP-HCP";"BSNIP2-HCP"];
colorRole = [repmat("Dataset",3,1);repmat("DatasetPair",6,1)];
colorName = displayLabel;
Specs = table(runA,runB,group,displayLabel,colorRole,colorName, ...
    'VariableNames',{'RunA','RunB','Group','DisplayLabel', ...
    'ColorRole','ColorName'});
end

function Specs = external_comparison_specification()
run = ["GSP_ERBM";"GSP_InfoMax";"BSNIP2_ERBM"; ...
    "BSNIP2_InfoMax";"HCP_ERBM";"HCP_InfoMax"];
dataset = ["GSP";"GSP";"BSNIP2";"BSNIP2";"HCP";"HCP"];
algorithm = ["ERBM";"InfoMax";"ERBM";"InfoMax";"ERBM";"InfoMax"];
group = dataset;
displayLabel = algorithm;
colorRole = repmat("Algorithm",numel(run),1);
colorName = algorithm;
Specs = table(run,dataset,algorithm,group,displayLabel,colorRole,colorName, ...
    'VariableNames',{'Run','Dataset','Algorithm','Group','DisplayLabel', ...
    'ColorRole','ColorName'});
end

function [Long,Matrix] = assemble_internal_data(source,Specs,domains)
required = {'RunA','RunB','Domain','Abbrev','Dice'};
assert_table_columns(source,required,'internal domain comparison');
nDomains = numel(domains);
nColumns = height(Specs);
Matrix = nan(nDomains,nColumns);
rows = cell(nDomains*nColumns,9);
cursor = 0;
for c = 1:nColumns
    for d = 1:nDomains
        keep = string(source.RunA)==Specs.RunA(c) & ...
            string(source.RunB)==Specs.RunB(c) & ...
            string(source.Domain)==domains(d);
        if nnz(keep) ~= 1
            error('COMPASS:DomainDiceFigureInternalRowCount', ...
                'Expected one row for %s versus %s, %s.', ...
                Specs.RunA(c),Specs.RunB(c),domains(d));
        end
        value = double(source.Dice(keep));
        Matrix(d,c) = value;
        cursor = cursor+1;
        rows(cursor,:) = {Specs.Group(c),Specs.DisplayLabel(c), ...
            Specs.RunA(c),Specs.RunB(c),domains(d), ...
            string(source.Abbrev(keep)),value,Specs.ColorRole(c), ...
            Specs.ColorName(c)};
    end
end
Long = cell2table(rows,'VariableNames',{'Group','Comparison', ...
    'RunA','RunB','Domain','Abbrev','Dice','ColorRole','ColorName'});
end

function [Long,Matrix] = assemble_external_data(source,Specs,domains)
required = {'Run','Dataset','Algorithm','Domain','Abbrev','Dice'};
assert_table_columns(source,required,'NeuroMark domain comparison');
nDomains = numel(domains);
nColumns = height(Specs);
Matrix = nan(nDomains,nColumns);
rows = cell(nDomains*nColumns,9);
cursor = 0;
for c = 1:nColumns
    for d = 1:nDomains
        keep = string(source.Run)==Specs.Run(c) & ...
            string(source.Domain)==domains(d);
        if nnz(keep) ~= 1
            error('COMPASS:DomainDiceFigureNeuromarkRowCount', ...
                'Expected one NeuroMark row for %s, %s.', ...
                Specs.Run(c),domains(d));
        end
        value = double(source.Dice(keep));
        Matrix(d,c) = value;
        cursor = cursor+1;
        rows(cursor,:) = {Specs.Group(c),Specs.DisplayLabel(c), ...
            Specs.Run(c),Specs.Dataset(c),Specs.Algorithm(c),domains(d), ...
            string(source.Abbrev(keep)),value,Specs.ColorName(c)};
    end
end
Long = cell2table(rows,'VariableNames',{'Group','Comparison', ...
    'Run','Dataset','Algorithm','Domain','Abbrev','Dice','ColorName'});
end

function assert_table_columns(T,required,label)
missing = string(required(~ismember(required,T.Properties.VariableNames)));
if ~isempty(missing)
    error('COMPASS:DomainDiceFigureMissingColumns', ...
        '%s table lacks columns: %s',label,strjoin(missing,', '));
end
end

function medians = column_medians(values)
medians = nan(1,size(values,2));
for k = 1:size(values,2)
    valid = values(isfinite(values(:,k)),k);
    if ~isempty(valid), medians(k) = median(valid); end
end
end

function T = make_column_summary(panel,Specs,values,medians)
n = height(Specs);
Panel = repmat(string(panel),n,1);
Group = string(Specs.Group);
Comparison = string(Specs.DisplayLabel);
MedianDice = medians(:);
ValidDomains = sum(isfinite(values),1)';
T = table(Panel,Group,Comparison,ValidDomains,MedianDice);
end
