# COMPASS paper figure reproduction

This directory is the portable, reviewer-facing route for reproducing the
figures in the COMPASS manuscript. It is intentionally narrower than the full
internal analysis workspace.

## Quick run without GIFT

Open `Run_COMPASS.m` in the repository root and press Run. See the
[root README](../README.md) for requirements, expected outputs and scope.
The launcher passes `UseReferenceOverlays=true` to copy the two original
manuscript overlay PNGs after checking their hashes. These are marked as
curated assets in the output manifest. The gallery groups individual panels
by figure number. LaTeX captions remain in the article and supplement.

## Reproduce the figures with GIFT

From the repository root in MATLAB:

```matlab
setup_COMPASS();
outputs = reproduce_COMPASS_paper_figures();
```

By default, figures are written to `paper_replication/output/figures`, and a
machine-readable manifest is written to
`paper_replication/output/data/paper_figure_manifest.csv`.

The reproducer first verifies all files in `source_data` against SHA-256 hashes
in `source_data_manifest.csv`. It then calls the same plotting functions used
by `PaperFigureDriver.m`. GIFT is required for the merged-domain anatomical
overlay because that figure uses GIFT's composite slice renderer; configure it
with `COMPASS_GIFT_ROOT` when it is not in the default location.

## What is included

- figure-level class, tier, anatomy, domain, matching, agreement, Dice,
  sensitivity, perturbation, and template-utility values;
- the full-cohort and two site-balanced split-half 54-network FNC matrices,
  display order, and half sizes;
- the elapsed time and two standardized GSP ERBM group-mean traces plotted
  in the Methods worked example;
- union-merged domain masks and a geometry-only reference NIfTI;
- median-pair and other curated component panels needed by composite figures.

The package does **not** include raw or preprocessed fMRI, subject identifiers,
subject-level time courses, subject-level FNC matrices, complete constrained-ICA
outputs, or the private study directory layout.

## Maintainer refresh after a full rerun

After running the full configured analysis and the relevant sections of
`PaperFigureDriver.m`, including both FNC exports in section 6 and the
Methods worked example, review the generated figures and then run:

```matlab
freeze_COMPASS_paper_source_data();
reproduce_COMPASS_paper_figures();
```

The freeze function reads the reviewed figure-level products beneath
`figure_generation/output`, prunes subject-level FNC data, sanitizes absolute
paths, updates `source_data`, and rewrites the hash manifest. It is a release
maintenance tool; it is not needed by reviewers.
