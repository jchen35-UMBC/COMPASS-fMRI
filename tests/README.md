# COMPASS tests

The test tree separates portable verification from checks that require the
configured manuscript datasets:

- `public/`: deterministic synthetic unit, integration, and regression tests;
- `local/`: manuscript-data geometry and numeric-regression checks;
- `local/fixtures/`: compact expected summaries for the corrected results.

The public test suite uses small synthetic inputs whose expected behavior can
be derived directly from the definitions in the manuscript appendix. Tests
are divided by scientific responsibility rather than collected in one large
workflow:

- `public/test_COMPASS_tissue.m`: mask-role unions, regional overlaps, and tiers;
- `public/test_COMPASS_spatial.m`: 26-neighbor clusters and fragmentation tiers;
- `public/test_COMPASS_temporal.m`: standardized time-course features and concerns;
- `public/test_COMPASS_anatomy.m`: atlas localization, seven-domain construction,
  laterality, review flags, and manual/header affine equivalence;
- `public/test_COMPASS_core_policy.m`: configuration use and priority classes;
- `public/test_COMPASS_domain_assignment.m`: downstream domain membership policy;
- `public/test_COMPASS_analysis_methods.m`: Hungarian matching and merged-map union;
- `public/test_COMPASS_reported_analysis_math.m`: known-answer Dice, conditional
  agreement, template-fidelity/sign-alignment, and Fisher-z FNC calculations;
- `public/test_COMPASS_end_to_end.m`: file loading and the complete characterization,
  priority, and domain-assignment path on one synthetic dataset;
- `public/test_COMPASS_sensitivity.m`: prespecified threshold-variant contracts;
- `public/test_COMPASS_perturbations.m`: controlled perturbation invariants;
- `public/test_COMPASS_configuration.m`: environment and configuration contracts;
- `public/test_COMPASS_figure_provenance.m`: curated manuscript-asset provenance;
- `public/test_COMPASS_paper_replication.m`: frozen figure-input integrity and
  exclusion of subject-level FNC arrays;
- `public/test_COMPASS_geometry.m`: strict NIfTI size, voxel, affine, and
  world-bound validation.
- `public/test_COMPASS_mask_preparation.m`: production-equivalent normalized
  group functional-intensity calculation, privacy-safe audit files, and mask
  set validation.

Run all data-independent tests from the repository root:

```matlab
results = run_COMPASS_tests();
```

These tests deliberately avoid the private study decompositions. Full-study
regression checks belong in a separate, optional suite because they require
the configured GSP, BSNIP2, HCP, NeuroMark, and constrained-ICA products.

