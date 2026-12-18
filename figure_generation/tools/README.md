# Figure authoring and provenance tools

The validation and staging functions in this directory are part of the
normal manuscript workflow:

- `validate_COMPASS_figure_assets` verifies curated-file hashes.
- `validate_COMPASS_manuscript_figures` audits LaTeX references against the
  provenance registry.
- `stage_COMPASS_manuscript_figures` copies reviewed finals into a manuscript
  directory without silently overwriting different files.
- `copy_COMPASS_curated_figure_assets` stages exact GIFT panels into a
  generated subsection output.
- `prepare_COMPASS_median_pair_images` is called by the matched-correlation
  suite to render median-nearest component pairs.

Exploratory ranking helpers used while designing the representative panels
are kept in the local `experiments/figure_authoring` workbench and are not
part of the submission-facing figure pipeline. The reviewed component IDs
and source images are frozen in the curated asset registry.
