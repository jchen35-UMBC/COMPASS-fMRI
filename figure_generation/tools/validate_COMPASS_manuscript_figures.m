function report = validate_COMPASS_manuscript_figures(manuscriptFile,options)
%VALIDATE_COMPASS_MANUSCRIPT_FIGURES Audit LaTeX figure provenance.
%   REPORT = VALIDATE_COMPASS_MANUSCRIPT_FIGURES(FILE) extracts every
%   \includegraphics reference, resolves it through the authoritative
%   provenance registry, and verifies that the registered final file exists.

arguments
    manuscriptFile (1,1) string
    options.RequireFinalFiles (1,1) logical = true
    options.VerifyCuratedAssets (1,1) logical = true
    options.ThrowOnFailure (1,1) logical = true
end

assert(isfile(manuscriptFile), ...
    'COMPASS:PaperFigures:MissingManuscript', ...
    'LaTeX manuscript was not found: %s',manuscriptFile);
paths = make_COMPASS_figure_paths();
assert(isfile(paths.ProvenanceManifest), ...
    'COMPASS:PaperFigures:MissingProvenanceManifest', ...
    'Figure provenance manifest was not found: %s', ...
    paths.ProvenanceManifest);

registry = readtable(paths.ProvenanceManifest,"TextType","string", ...
    'VariableNamingRule','preserve');
required = ["ManuscriptFile","FigureLabel","GenerationClass", ...
    "Generator","SourcePath","SourceAssets","Notes"];
assert(all(ismember(required,string(registry.Properties.VariableNames))), ...
    'COMPASS:PaperFigures:InvalidProvenanceManifest', ...
    'Figure provenance manifest does not contain the required columns.');
assert(numel(unique(lower(registry.ManuscriptFile))) == height(registry), ...
    'COMPASS:PaperFigures:DuplicateProvenanceRows', ...
    'Each manuscript filename must occur exactly once in the registry.');

latex = fileread(manuscriptFile);
tokens = regexp(latex, ...
    '\\includegraphics(?:\[[^\]]*\])?\s*\{([^}]+)\}', ...
    'tokens');
references = strings(numel(tokens),1);
for token = 1:numel(tokens)
    references(token) = string(tokens{token}{1});
end
references = unique(references,'stable');

registered = false(numel(references),1);
registryRow = nan(numel(references),1);
sourceFile = strings(numel(references),1);
sourceExists = false(numel(references),1);
for reference = 1:numel(references)
    match = find(strcmpi(registry.ManuscriptFile,references(reference)));
    if numel(match) ~= 1
        continue
    end
    registered(reference) = true;
    registryRow(reference) = match;
    sourceFile(reference) = fullfile(paths.FigureRoot, ...
        replace(registry.SourcePath(match),"/",filesep));
    sourceExists(reference) = isfile(sourceFile(reference));
end

generationClass = strings(numel(references),1);
generator = strings(numel(references),1);
figureLabel = strings(numel(references),1);
sourceAssets = strings(numel(references),1);
notes = strings(numel(references),1);
for reference = find(registered)'
    row = registryRow(reference);
    generationClass(reference) = registry.GenerationClass(row);
    generator(reference) = registry.Generator(row);
    figureLabel(reference) = registry.FigureLabel(row);
    sourceAssets(reference) = registry.SourceAssets(row);
    notes(reference) = registry.Notes(row);
end

report = table(references,registered,figureLabel,generationClass, ...
    generator,sourceFile,sourceExists,sourceAssets,notes, ...
    'VariableNames',{'ManuscriptFile','Registered','FigureLabel', ...
    'GenerationClass','Generator','SourceFile','SourceExists', ...
    'SourceAssets','Notes'});

assetAudit = table();
if options.VerifyCuratedAssets
    assetAudit = validate_COMPASS_figure_assets( ...
        ThrowOnFailure=options.ThrowOnFailure);
end

failed = ~report.Registered;
if options.RequireFinalFiles
    failed = failed | ~report.SourceExists;
end
if options.ThrowOnFailure && any(failed)
    unregistered = report.ManuscriptFile(~report.Registered);
    missing = report.ManuscriptFile(report.Registered & ~report.SourceExists);
    error('COMPASS:PaperFigures:ManuscriptValidationFailed', ...
        ['Manuscript figure audit failed. Unregistered: %s. ' ...
         'Registered final files missing: %s.'], ...
        strjoin(unregistered,', '),strjoin(missing,', '));
end

report.Properties.UserData = struct( ...
    'ManuscriptFile',manuscriptFile, ...
    'ProvenanceManifest',paths.ProvenanceManifest, ...
    'AssetAudit',assetAudit);
end
