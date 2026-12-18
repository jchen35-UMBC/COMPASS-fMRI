# COMPASS manuscript analysis workflow

Run `setup_COMPASS` before starting an analysis session. Installation paths
are resolved by `make_COMPASS_environment`; no user-specific path is required
in the source code. `COMPASS_DATA_ROOT`, `COMPASS_OUTPUT_ROOT`, and
`COMPASS_GIFT_ROOT` can be used to configure another machine.

The user-facing workflow is `Driver.m`. Run its sections in order:

1. Generate or load the six primary COMPASS results using the reconstructed means.
2. Characterize priority classes, pillars, issues, and functional domains.
3. Run all reproducibility analyses.
4. Run the complete prespecified threshold-sensitivity analysis.
5. Use section 4a to regenerate its heatmap without recomputation.
6. Run the reported spatial, temporal, and tissue perturbations.
7. Run section 5a to summarize the perturbation trajectories.

Manuscript figures are regenerated separately with the independent sections
in `PaperFigureDriver.m`. Figure code reads saved analysis products and does
not rerun COMPASS characterization or the validation experiments. Curated
GIFT exports and the editable overview are stored beneath
`figure_generation/assets`; generated figure builds remain beneath
`figure_generation/output`.

Derived outputs are written beneath the configured `COMPASS_OUTPUT_ROOT`.
When that variable is not set, the default is `COMPASS_Final_Analysis` beside
the data root.

Primary COMPASS result MAT files remain in the `COMPASS_Results` directory
inside each dataset-by-algorithm source folder. Internal schema identifiers
protect against mixing outdated saved results with current rules; they do
not create version-specific final-analysis directories.

`RebuildCOMPASS` in Driver section 1 is `false` by default. Missing or
outdated results are still generated. Set it to `true` only to deliberately
recompute all six current-schema results.

The sensitivity suite validates the loaded reference configuration directly in
memory.

## Preparing the six temporal inputs

The manuscript catalog reads the reconstructed means from
`COMPASS_Final_Analysis/Inputs/Timecourses` beneath the data root. Override
their location with `COMPASS_TIMECOURSE_ROOT`. To recreate them from the
run-specific GIFT PCA matrices and aggregate mixing files, use:

```matlab
setup_COMPASS();
[manifest, counts] = prepare_COMPASS_pca_mean_timecourses("D:/");
```

The archive must contain the six run folders, including
`Output_BSNIP2_All_ERBM` for the historical `ALL_ERBM` files. Reconstruction
applies PCA2 dewhitening followed by PCA1 dewhitening to each numbered
participant block. The script checks ICA/PCA alignment, calibration against
GIFT, and float32 read-back. Each participant's time courses are detrended
and standardized after the initial HCP frames are removed. The mean gives
equal weight to each participant with data at a frame. The resulting lengths
are 119 frames for GSP, 224 for BSNIP2, and 1,190 for HCP. Between 1,075 and
1,079 participants contribute to each HCP frame.

The archive and the reconstructed study means are local inputs. The primary
result loader checks the temporal file hash and reference schema before
reusing cached results.

The reusable characterization entry point is `run_COMPASS_dataset`. The
remaining driver sections reproduce the manuscript analyses and are not
required when COMPASS is applied to a single new decomposition.

## Canonical figure style

All manuscript-facing plots obtain their colors, typography, dimensions,
and export settings from `make_COMPASS_figure_style.m`. The canonical
settings are:

- Algorithms: ERBM green (`#2CA02C`), InfoMax blue (`#1F77B4`).
- Datasets: BSNIP2 blue, GSP green, HCP red (`#D62728`).
- Tiers 1--4: green, blue, orange (`#E69F00`), red.
- Priorities A--E: green, blue, orange, purple (`#9467BD`), red.
- Typeface: Arial with final-size figure lettering in the 8--12 pt range.
- Exports: 300-DPI PNG plus vector PDF.

When algorithm and tier/priority appear together, color is reserved for the
tier/priority and algorithm is distinguished by line/marker convention
(ERBM solid/circle; InfoMax dashed/square). Diagnostic mask overlays remain
at their diagnostic resolution and are not treated as manuscript figures.

Every manuscript image is registered in
`figure_generation/assets/figure_provenance.csv`. Run
`validate_COMPASS_figure_assets` to verify curated-file hashes and
`validate_COMPASS_manuscript_figures` to audit a LaTeX source before staging
submission figures.

## Internal reruns and the submission snapshot

The configured-machine workflow remains the authoritative recomputation path:

1. rerun scientific analyses with `Driver.m` and
   `COMPASS_TemplateUtilityDriver.m` as needed;
2. rerun the corresponding `PaperFigureDriver.m` sections;
3. inspect the regenerated figures and source tables beneath
   `figure_generation/output`;
4. run `freeze_COMPASS_paper_source_data()` to update the portable snapshot;
5. run `reproduce_COMPASS_paper_figures()` from the frozen snapshot and verify
   the resulting manifest.

The freeze step deliberately excludes raw study data, subject identifiers,
subject time courses, and the 295 subject-level FNC matrices. It retains the
full-cohort and split-half group-mean FNC matrices, per-template summary values,
comparison-level results,
merged domain unions, and the few curated GIFT image panels required by the
published composites. Thus internal reruns retain all available detail while
the submission package exposes only what is required to reproduce the paper
figures.
