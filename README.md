# COMPASS-fMRI

COMPASS (Comprehensive Multi-Pillar Assessment of Spatial Sources) is a
MATLAB framework for characterizing spatial components estimated from fMRI.
It retains separate evidence for tissue and artifact plausibility, spatial
morphology, temporal regularity, and anatomical or functional localization.
The reference policy converts those measurements into pillar tiers, review
flags, priority classes, and functional-domain memberships without treating
the result as a universal neural-versus-artifactual label.

This repository contains the reference implementation used for the COMPASS
manuscript. The reusable component-characterization functions are separate
from the manuscript-specific reproducibility, sensitivity, perturbation, and
template-utility analyses.

## Start here: run the example and see the paper figures

1. Download the ZIP with **Code > Download ZIP** and extract it to a writable folder.
2. Open **Run_COMPASS.m** in MATLAB. Click **Run**. If prompted, select **Change Folder**.
3. Allow several minutes. When the Command Window reports **40/40**, an offline
   gallery opens in the desktop browser. If it does not open, use the printed
   path to open `index.html`. Click an image to see it at full resolution.

The quick run uses MATLAB (tested on R2025b for Windows) and Image Processing
Toolbox, with the default Java runtime. No GIFT setup, private data, atlas
download, FSL, or path editing is needed for this example.

### What the quick run does

| Step | Inputs | Expected result |
| --- | --- | --- |
| 1. Run COMPASS | Two synthetic components generated locally | Checks all four pillars, priority classes and domain selection |
| 2. Verify figure inputs | Bundled study summaries and images | Checks file hashes before plotting |
| 3. Build the gallery | Verified study outputs | 40 PNGs for Figures 1-9 and S1-S12 |

**How the example is synthetic.** The [example code](tests/public/test_COMPASS_end_to_end.m)
creates two 9 x 9 x 9 voxel maps, two 80-point sinusoidal time courses,
and artificial tissue and atlas masks in a temporary directory. One map
overlaps the simulated signal regions and should receive Class A and a
Visual assignment. The other overlaps the simulated artifact region and
should receive Class E with no domain assignment. These checks exercise
the software on known inputs. The manuscript figures use separate study data.

**How the figures are produced.** MATLAB plots or assembles 29 images
and includes 11 supplied images (the overview, eight spatial/tissue panels
and two GIFT overlays). The gallery identifies each source. The 40/40
count checks file presence and readable image headers.

Each run writes to a fresh subfolder of `paper_replication/output/quick_run/`.
The `data` directory contains input checks and an export manifest. The
`figures` directory also includes extra plots produced by the plotting routines.

**Scope.** The example runs COMPASS on synthetic data. It does not recompute
the study results from participant scans. The optional GIFT workflow below
renders the two overlays from saved masks. The full study workflow requires
separately authorized inputs. See [paper replication](paper_replication/README.md).

## Requirements for full analysis

- MATLAB with NIfTI support
- Image Processing Toolbox (`bwconncomp`)
- Statistics and Machine Learning Toolbox (`matchpairs`)
- Group ICA of fMRI Toolbox (GIFT), for reading GIFT component outputs

The submission package was validated with MATLAB R2025b and GIFT 4.0c on
Windows. Other compatible MATLAB/GIFT releases may work but were not part of
the final release validation.

The release includes resampled Harvard--Oxford and cerebellar maps.
For a new characterization, first run `prepare_COMPASS_yeo_atlas(sourceFile)`
using the input described in `AnatomicalAtlases/README.md`. The frozen paper
figures and synthetic tests can run without preparing the Yeo map.
To also re-render the anatomical overlays, configure GIFT and run `setup_COMPASS(); reproduce_COMPASS_paper_figures();`.
The installation validator below checks the full analysis environment.

FSL is additionally required only when generating a new dataset-specific
tissue/artifact mask set. The study-derived GSP, BSNIP2, and HCP masks and
their source images are not redistributed.

## Setup

Add the repository root to MATLAB and run:

```matlab
environment = setup_COMPASS();
validate_COMPASS_installation(environment);
```

By default, COMPASS derives its paths from the repository location. A
different installation can be configured with environment variables:

```text
COMPASS_DATA_ROOT    directory containing the decomposition folders
COMPASS_OUTPUT_ROOT  directory for derived analysis outputs
COMPASS_GIFT_ROOT    root of the GIFT standalone or source installation
COMPASS_CLUSTER_ROOT remote workspace used only for MOO-ICAR batch generation
```

The same values can be supplied directly:

```matlab
environment = setup_COMPASS(struct( ...
    'DataRoot', "/path/to/data", ...
    'OutputRoot', "/path/to/results", ...
    'GiftRoot', "/path/to/gift", ...
    'ClusterRoot', "/remote/path/to/COMPASS_TemplateUtility"));
```

## Characterizing one decomposition

`run_COMPASS_dataset` is the main programmatic entry point. Its input is a
scalar configuration struct containing the component NIfTI, corresponding time
courses in the original frame coordinates, functional mask, tissue-mask
directory, atlas directory, and TR.

```matlab
environment = setup_COMPASS();
catalog = make_COMPASS_dataset_catalog(environment);

config = catalog(1);              % GSP ERBM in the manuscript catalog
config.SaveResult = false;
config.GenerateAlignmentOverlay = false;
result = run_COMPASS_dataset(config);

head(result.ComponentPriorityTable)
```

For a new dataset, construct the same fields rather than editing a source
file. `make_COMPASS_reference_config` returns the complete characterization
policy; pass overrides in `config.COMPASSConfig` only when intentionally
evaluating another policy.

## Core functions

- `evaluate_COMPASS_tissue` measures signal-support and artifact-region evidence.
- `evaluate_COMPASS_spatial` characterizes connected-cluster organization.
- `evaluate_COMPASS_temporal` evaluates time-course regularity. The manuscript
  uses reconstructed participant means for this diagnostic. Priority classes
  use tissue, spatial, and anatomical evidence. Domain selection requires
  both overlap measures when any pillar reaches Tier 3 or 4.
- `evaluate_COMPASS_anatomy` adds anatomical and functional-domain context.
- `classify_COMPASS_components` applies the documented priority policy.
- `assign_COMPASS_functional_domains` constructs downstream domain memberships.

Each module accepts explicit inputs and returns a result struct plus a table.
No module depends on variables in the caller's workspace.

## Reproducing the manuscript analyses

The study data are not redistributed with this code. After configuring the
six decomposition folders, configure the reconstructed group means before
running `Driver.m`. The manuscript uses PCA back-projected, within-participant
standardized time courses averaged across available participants at each
scan-relative frame. HCP excludes its first 10 frames before calibration.
See `COMPASS_FINAL_WORKFLOW.md` for input preparation.

The driver loads or generates the primary component profiles and then runs the
characterization, reproducibility, threshold-sensitivity, and perturbation
analyses. `COMPASS_TemplateUtilityDriver.m` contains the separate constrained-
ICA template-utility workflow. `PaperFigureDriver.m` regenerates individual
Results figure sets without rerunning those scientific analyses. See
`COMPASS_FINAL_WORKFLOW.md` for the output layout and analysis sequence.
`ManuscriptFigureDriver.m` verifies curated assets, audits LaTeX image
references, and stages reviewed final files for compilation.

### Optional figure workflow with GIFT

The public paper package does not require the private study decompositions or
subject-level constrained-ICA outputs. It contains a frozen, non-identifiable
snapshot of the exact values consumed by the paper figures. To redraw the
figures including the anatomical overlays, configure GIFT and run:

```matlab
environment = setup_COMPASS();
outputs = reproduce_COMPASS_paper_figures();
```

The regenerated PNG/PDF files and an export manifest are written beneath
`paper_replication/output`. The function verifies every frozen input against
`paper_replication/source_data_manifest.csv` before plotting. The snapshot
contains no subject identifiers, raw fMRI data, subject time courses, or
subject-level FNC matrices.

For maintainers, rerun `Driver.m` and the relevant sections of
`PaperFigureDriver.m`. Use `COMPASS_TemplateUtilityDriver.m` for a new
constrained-ICA evaluation if its spatial priors or extraction data change.
After reviewing the results, refresh the public
snapshot with:

```matlab
freeze_COMPASS_paper_source_data();
```

This design keeps full-study recomputation convenient on configured machines
while giving reviewers a portable path through the same plotting functions.

## Preparing masks for another authorized dataset

The release includes the separate `mask_preparation` workflow used for the
reported datasets. It first builds a normalized group functional-intensity
reference from authorized local 4-D scans and the original GIFT functional
mask, then applies the traced FSL calculations that produce the nine
binary/probability mask pairs consumed by COMPASS.

Start with `mask_preparation/README.md`. The directory also contains a
production-provenance record with hashes of the source scripts that were
actually used. It contains code only: no subject images, group mean-EPI
files, or derived GSP/BSNIP2/HCP masks.

## Building a clean release archive

After validation, stage the allowlisted public boundary with:

```matlab
release = build_COMPASS_release_package();
```

This creates `release_build/COMPASS-fMRI` and a ZIP archive while excluding
local outputs, study data, archives, legacy code, diagnostics, and experiments.
The staged directory includes `RELEASE_MANIFEST.csv` with SHA-256 hashes. The
original COMPASS software is distributed under the BSD 3-Clause License.

## Tests

Run the data-independent tests with:

```matlab
results = run_COMPASS_tests();
```

The modular suite uses small synthetic inputs with independently derived
expected values. It covers each characterization pillar, priority and domain
policy, a complete synthetic run through the public dataset driver, threshold
variants, controlled perturbation invariants, Hungarian matching, merged-domain
Dice, conditional agreement, template-fidelity/sign-alignment calculations,
Fisher-z FNC averaging, configuration, and figure provenance.
See `tests/README.md` for the test-to-method map.

## Repository layout

- `src`: reusable COMPASS characterization and input-validation functions
- Root MATLAB files: setup, drivers, and manuscript-specific analyses
- `AnatomicalAtlases`: atlases resampled to the analysis grid
- `figure_generation`: collectors, plots, subsection suites, curated source
  assets, and manuscript figure-provenance tools
- `paper_replication`: portable frozen figure inputs, integrity manifest,
  reviewer-facing reproducer, and maintainer snapshot tool
- `mask_preparation`: portable, provenance-traced group functional-intensity
  and FSL tissue/artifact mask construction used by the reported analyses
- `tests/public`: portable synthetic unit, integration, and regression tests

See `ANALYSIS_SCOPE.md` for the manuscript-to-code map and
`THIRD_PARTY_NOTICES.md` for third-party resources.

## License

Except where otherwise noted, the original COMPASS source code and its
associated software documentation are licensed under the BSD 3-Clause
License. Copyright (c) 2026 Jianda Chen.

The BSD license does not apply to study data, subject- or dataset-derived
products, third-party atlases or templates, or external software including
MATLAB, GIFT, FSL, and NeuroMark. Those materials remain subject to their
respective terms. See `THIRD_PARTY_NOTICES.md` and
`AnatomicalAtlases/README.md`.
