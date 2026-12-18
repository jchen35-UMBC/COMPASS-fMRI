# Dataset-specific mask preparation

COMPASS requires dataset-specific tissue and artifact maps in the same grid
as the group ICA decomposition. The study-derived GSP, BSNIP2, and HCP maps
are not redistributed. This directory contains the portable preparation
code used to generate them from authorized local data.

## Stage 1: functional-intensity reference

Run `build_COMPASS_group_mean_epi` in MATLAB with a directory containing the
authorized preprocessed 4-D fMRI scans and the dataset's GIFT functional
mask. For every compatible scan, the function:

1. calculates its temporal mean;
2. finds the median positive intensity inside the GIFT mask;
3. divides the complete mean-EPI image by that median; and
4. averages the normalized images with equal weight.

The public QC tables contain candidate indices, dimensions, rejection
reasons, and normalization values, but no source paths or identifiers.

## Stage 2: tissue and artifact maps

Run the Bash script in Linux or WSL with FSL available:

```bash
bash prepare_COMPASS_tissue_masks.sh \
  --group-mean-epi /private/GSP_group_meanEPI.nii.gz \
  --functional-mask /private/GSP_GIFT_mask.nii \
  --anatomical-mask /private/MNI_anatomical_mask.nii.gz \
  --gm-prob /private/MNI_GM_probability.nii.gz \
  --wm-prob /private/MNI_WM_probability.nii.gz \
  --csf-prob /private/MNI_CSF_probability.nii.gz \
  --output-dir /private/GSP_COMPASS_masks
```

The anatomical mask and GM/WM/CSF probability maps must be the same MNI
priors used for the analysis or an explicitly documented equivalent. The
script resamples them to the supplied GIFT-mask geometry and preserves the
GIFT mask as the final analysis support.

COMPASS consumes these nine binary/probability pairs:

- `GM`
- `GMWMlenient`
- `WM`
- `CSF`
- `Edge`
- `Susceptibility`
- `Subepe`
- `OutbrainOnly`
- `NotGM`

Run `validate_COMPASS_tissue_mask_set(maskDirectory,functionalMask)` after
generation. Do not put subject data, private QC path audits, group mean-EPI
references, or generated study masks in a public source-code repository
unless the corresponding data-use terms explicitly permit redistribution.

See `PROVENANCE.md` for the relationship between these portable files and
the exact production scripts.
