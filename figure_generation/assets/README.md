# Curated figure assets

This directory contains curated figure inputs and approved manuscript assets.

The repository distinguishes three provenance classes:

1. **MATLAB** — the complete manuscript figure is generated from saved
   analysis results.
2. **MATLAB + curated assets** — MATLAB performs the layout and annotation,
   while exact GIFT-rendered source panels are retained here as inputs.
3. **Editable design asset** — an editorial figure is maintained in an
   editable authoring format and exported directly for the manuscript.

The conceptual COMPASS overview is an editable design asset. Its PowerPoint
source and final PNG are stored under `overview`. The `gift_exports`
directories contain exact scientific-rendering outputs used by hybrid
figures or directly by LaTeX. They should not be redrawn with generative
tools or silently retouched.

`worked_example` holds the two approved manuscript PNGs for GSP ERBM IC42
and IC87. The MATLAB renderer uses the original GIFT exports in
`gift_exports/priority_class_examples` and the standardized time courses in
`paper_replication/source_data`.

`source_asset_manifest.csv` records the size and SHA-256 digest of every
curated file. Run `validate_COMPASS_figure_assets` after changing an asset.
An intentional asset replacement requires updating both its provenance note
and its recorded digest.

`figure_provenance.csv` maps every unique `\includegraphics` filename in the
current manuscript to its generator or authoritative asset. Routine MATLAB
exports are written to `figure_generation/output` by `PaperFigureDriver.m`.
