# COMPASS spatial-template utility analysis

This workflow reproduces the manuscript's practical template-use
experiment. It evaluates whether the prespecified GSP ERBM expanded set can
serve as spatial priors in independent BSNIP2 participants. It is not an
optimization of COMPASS thresholds and does not construct a definitive
atlas.

## Reported template banks

The analysis contains exactly three banks:

| Bank | Contents |
|---|---|
| `COMPASS_Selected` | 54 GSP ERBM components in the expanded functional-domain set |
| `COMPASS_NotRetained` | the other 46 components from the same decomposition |
| `Neuromark` | 53 supplied NeuroMark spatial templates |

`freeze_COMPASS_template_banks.m` derives the two COMPASS banks from the
saved GSP ERBM characterization before evaluating BSNIP2 outputs. The
function saves the bank images, component audit, and frozen manifest under
the configured template-utility output directory.

## Evaluation mask

`make_COMPASS_template_evaluation_mask.m` intersects the six dataset--
algorithm functional masks with the voxels supported by at least one
NeuroMark template. The resulting mask is fixed across all three banks and
both blind BSNIP2 comparisons.

## Constrained extraction

`write_COMPASS_mooicar_batches.m` writes GIFT MOO-ICAR batches for a small
engineering smoke test and for the full 295-participant analysis. The smoke
test checks execution only and is not a scientific analysis. Full jobs use
the same subjects, subject order, BSNIP2 mask, TR, preprocessing, and output
scaling for every bank.

After the completed cluster outputs are copied to
`TemplateUtility/MOOICARResults/<Bank>`, run
`evaluate_COMPASS_mooicar_outputs.m`. It calculates only the two spatial
outcomes reported in the manuscript:

1. **Template fidelity:** absolute spatial correlation between each prior
   and its corresponding subject-specific constrained map, summarized by
   the median across 295 subjects for each prior.
2. **Blind group-ICA correspondence:** subject-specific maps are sign-
   aligned to their prior and averaged within template. Rectangular
   Hungarian matching then compares these group-average constrained maps
   separately with the 100-component BSNIP2 ERBM and InfoMax decompositions.

The principal outputs are:

- `mooicar_bank_summary.csv`
- `mooicar_component_metrics.csv`
- `mooicar_group_average_blind_match_metrics.csv`
- `COMPASS_mooicar_evaluation.mat`

## Temporal FNC

The paper additionally reports static temporal FNC for the 54 networks
obtained from the COMPASS-selected bank. The figure collector linearly
detrends each participant's constrained time courses, calculates the
54-by-54 Pearson-correlation matrix, averages matrices in Fisher-z space,
and transforms the mean back to Pearson correlation for display. This step
does not alter the spatial template-utility outcomes.

Section 6 of `PaperFigureDriver.m` uses the full cohort by default. Set
`Subsection6SplitHalf = true` to draw two FNC heatmaps from nonoverlapping,
site-balanced halves. The split uses the saved MOO-ICAR batch subject table
and the same extracted time courses. Both figures use the same component
order and color limits. Subset exports are written under
`figure_generation/output/results_subsection_6/fnc_subsets/` by default.

The figure suite also accepts `SplitHalf=true, SplitSeed=1731` directly.
For custom subsets, pass `SubjectGroups` in place of `SplitHalf`. Provide a
table with one row per included participant, a numeric `SubjectIndex`
matching the GIFT `_sub<number>_` in the output filename, and a `Group`
label. Each distinct label produces a heatmap, ordered by first appearance.

## Running the workflow

Open `COMPASS_TemplateUtilityDriver.m` and run its sections in order:

1. load the six finalized COMPASS results;
2. freeze the three template banks;
3. construct the common evaluation mask;
4. generate smoke and full MOO-ICAR batch files;
5. evaluate the completed full MOO-ICAR outputs.

Paths and fixed extraction settings are defined in
`make_COMPASS_template_utility_config.m`. Generated study data and GIFT
outputs are not part of the source release.
