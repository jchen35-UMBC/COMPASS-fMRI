# Manuscript analysis scope

This file defines the submission-facing analysis boundary. Code in the
release implements a method, metric, table, or figure described in the
COMPASS manuscript or appendix. Local exploratory and historical material
is kept outside this boundary.

## Core characterization

| Manuscript element | Maintained implementation |
|---|---|
| Tissue and artifact plausibility | `src/evaluate_COMPASS_tissue.m` |
| Spatial morphology | `src/evaluate_COMPASS_spatial.m` |
| Temporal regularity | `src/evaluate_COMPASS_temporal.m` |
| Reconstructed participant-mean time courses | `prepare_COMPASS_pca_mean_timecourses.m` |
| Anatomical and functional localization | `src/evaluate_COMPASS_anatomy.m` |
| Priority classes | `src/classify_COMPASS_components.m` |
| Expanded functional-domain set | `src/assign_COMPASS_functional_domains.m` |
| Six dataset--algorithm decompositions | `run_COMPASS_dataset.m`, `run_COMPASS_all.m` |
| Dataset-specific tissue/artifact maps | `mask_preparation/build_COMPASS_group_mean_epi.m`, `mask_preparation/prepare_COMPASS_tissue_masks.sh` |

The continuous diagnostics retained by these modules are described in the
appendix, including spatial focality and fragmentation diagnostics, gradient
rank, autocorrelation, and spectral temporal quantities. They are not hidden
inputs to the reference tiers unless the manuscript explicitly says so.

## Manuscript analyses

| Manuscript analysis | Maintained implementation |
|---|---|
| Characterization profiles and expanded-set composition | `run_COMPASS_characterization_suite.m`, `summarize_COMPASS_expanded_domain_set.m` |
| Nine component-level spatial comparisons | `run_COMPASS_cross_run_reproducibility.m`, `compare_COMPASS_spatial_reproducibility.m` |
| Exact characterization and contextual-domain agreement | `run_COMPASS_matched_characterization_agreement.m` |
| Merged-domain Dice among COMPASS decompositions | `run_COMPASS_domain_coverage_reproducibility.m` |
| Merged-domain Dice against NeuroMark | `run_COMPASS_Neuromark_domain_coverage.m` |
| Prespecified threshold sensitivity | `run_COMPASS_threshold_sensitivity.m`, `build_COMPASS_sensitivity_configurations.m` |
| Controlled spatial, temporal, and tissue perturbations | `run_COMPASS_perturbation_validation.m` and the three `apply_COMPASS_*` perturbation functions |
| Spatial-template utility | `freeze_COMPASS_template_banks.m`, `make_COMPASS_template_evaluation_mask.m`, `write_COMPASS_mooicar_batches.m`, `evaluate_COMPASS_mooicar_outputs.m` |
| Selected-network full-sample and split-half temporal FNC | `figure_generation/collectors/collect_COMPASS_selected_connectivity_heatmap_data.m` |

`Driver.m` reproduces the characterization, reproducibility, sensitivity,
and perturbation analyses. `COMPASS_TemplateUtilityDriver.m` reproduces the
separate constrained-ICA workflow. `PaperFigureDriver.m` reads the saved
scientific results and regenerates manuscript figures without changing those
results. `paper_replication/reproduce_COMPASS_paper_figures.m` is the portable
reviewer-facing route: it redraws the same figures from frozen figure-level
inputs without access to the private study data. Maintainers refresh those
inputs only after a reviewed full rerun with
`paper_replication/freeze_COMPASS_paper_source_data.m`.

## Deliberately excluded from the release

- `archive`: frozen pre-cleanup and superseded workflows;
- `legacy`: older implementations kept only for local provenance;
- `experiments`: interactive development helpers;
- `diagnostics`: local data-integrity comparisons not used in the paper;
- `figure_generation/output`: generated figures and intermediate products;
- `paper_replication/output`: reviewer-facing generated figure builds;
- study data, GIFT results, MOO-ICAR outputs, and other generated analyses.

The `mask_preparation` source is included, but its subject-level inputs,
group functional-intensity references, and generated study masks are not.

The frozen files in `paper_replication/source_data` are part of the release
boundary. They contain paper-level source values, merged domain unions, and
curated component panels, but exclude subject identifiers, subject time
courses, subject-level FNC matrices, and raw or preprocessed fMRI.

The excluded directories are not added by `setup_COMPASS.m` and are listed
in `.gitignore`. `build_COMPASS_release_package.m` stages an explicit
allowlist from the maintained boundary; use it instead of publishing or
manually zipping the entire local working directory.
