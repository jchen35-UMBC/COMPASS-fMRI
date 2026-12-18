# COMPASS manuscript figure system

This directory contains the code and curated inputs used to reproduce the
COMPASS manuscript figures. Figure generation is intentionally separate from
ICA estimation and from the scientific analyses that create the saved result
tables and maps.

`PaperFigureDriver.m` remains the interactive entry point. Each MATLAB section
corresponds to a manuscript figure or Results subsection and runs after its
saved analysis inputs exist.

## Directory layout

- `collectors` reads saved results and constructs audited plotting tables.
- `plots` contains rendering functions with no study-path decisions.
- `suites` combines collectors, plots, exports, and source-data manifests for
  one manuscript subsection.
- `tools` contains asset validation, figure staging, ranking, and reusable
  rendering helpers.
- `assets` contains curated inputs and approved manuscript exports.
- `output` contains disposable generated figures and figure-source tables.

`setup_COMPASS_figure_generation` adds only the active code directories to
the MATLAB path. It does not add `assets` or `output`.

## Provenance classes

Every unique LaTeX image is registered in
`assets/figure_provenance.csv` as one of three classes.

### MATLAB

The complete figure is generated from saved numerical results or saved
spatial support maps. Examples include the characterization distributions,
Hungarian correspondence, agreement figures, Dice heatmaps, threshold
sensitivity, temporal perturbation traces, and template-utility plots.

### MATLAB + curated assets

MATLAB controls the composition and annotations, while exact GIFT-rendered
panels are stored under `assets/gift_exports`. This applies to the
priority-class example figure and the selected-template montage. It preserves
the scientific renderer's pixels without requiring a second implementation
of the GIFT display interface.

### Editable design asset

The COMPASS workflow overview is editorial artwork rather than a quantitative
plot. Its authoritative PowerPoint source and manuscript PNG are stored under
`assets/overview`.

The spatial and tissue perturbation panels are exact GIFT exports used
directly by LaTeX. They are curated source assets rather than MATLAB plots.
They can be intentionally rebuilt from the saved perturbation-state NIfTIs
with `regenerate_COMPASS_perturbation_render_assets`. The current panels use
an absolute display threshold of $|z|=1.64$; this visualization setting does
not change the reference COMPASS calculations or reported tiers.

## Running figure sections

From the repository root:

```matlab
setup_COMPASS();
```

Then open `PaperFigureDriver.m` and run only the section that needs updating.
The current sections generate:

1. characterization distributions and the hybrid priority-class composite;
2. expanded functional-domain membership figures;
3. Hungarian spatial correspondence;
4. exact characterization agreement;
5. contextual functional-domain agreement;
6. merged-domain Dice heatmaps and the main/appendix spatial overlays;
7. threshold sensitivity;
8. temporal perturbation panels while staging the curated spatial and tissue
   panels into the same output folder;
9. template-utility plots, the selected-template montage, and connectivity
   heatmaps;
10. the two worked-example panels in Methods.

The suite functions can also be called directly. For example:

```matlab
results = run_COMPASS_domain_dice_figure_suite();
overlays = run_COMPASS_merged_domain_overlay_figure_suite();
```

## Asset and manuscript validation

Verify that all curated files match their recorded hashes:

```matlab
assetAudit = validate_COMPASS_figure_assets();
```

Audit every `\includegraphics` reference in a manuscript against the figure
registry:

```matlab
report = validate_COMPASS_manuscript_figures("path/to/manuscript.tex");
```

Once the generated figures have been reviewed, stage the authoritative files
beside the LaTeX source:

```matlab
staging = stage_COMPASS_manuscript_figures( ...
    "path/to/manuscript.tex", Overwrite=false);
```

Staging refuses to replace a different existing file unless `Overwrite=true`
is supplied explicitly. It writes a SHA-256 staging manifest beside the
manuscript.

## Output policy

Generated output is excluded from source control. The source release should
contain figure code, curated assets, their provenance manifests, and the data
needed by the analysis workflows—not an accumulation of intermediate PNG,
FIG, MAT, NIfTI, and audit files.

The two approved worked-example PNGs are packaged under `assets/worked_example`.
To refresh them after reviewing a new render, copy the two PNGs from
`output/methods_worked_example/figures` and update their entries in
`assets/source_asset_manifest.csv`.

Quantitative plots are exported as 300-DPI PNG, vector PDF, and optionally
editable MATLAB FIG. Spatial overlays are PNG because their anatomical
backgrounds are raster renderings from GIFT.
