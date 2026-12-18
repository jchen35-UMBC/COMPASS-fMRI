# Atlas licensing and attribution

The root BSD-3-Clause license applies to the original COMPASS software, not
to the atlas files in this directory.

## Harvard--Oxford and cerebellar maps

`HarvardOxford_cort_prob_3mm.nii.gz` and
`HarvardOxford_sub_prob_3mm.nii.gz` are resampled derivatives of the
Harvard--Oxford probability atlases. `Cerebellum_MNIfnirt_prob_3mm.nii.gz`
is a resampled derivative of the FSL/Diedrichsen cerebellar probability
atlas. FSL identifies the Harvard--Oxford and Cerebellum atlases as licensed
under Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA
4.0): https://creativecommons.org/licenses/by-sa/4.0/

These files were resampled to the COMPASS 3-mm analysis grid; they were not
created by the COMPASS authors. Cite the corresponding primary atlas
publications identified in the manuscript.

## Yeo seven-network map

Obtain the [Yeo 2011 MNI152 atlas](https://surfer.nmr.mgh.harvard.edu/fswiki/CorticalParcellation_Yeo2011)
and extract `Yeo2011_7Networks_MNI152_FreeSurferConformed1mm.nii.gz`.
Use the standard seven-network file. The LiberalMask variant has different labels.
From the COMPASS root, run:

```matlab
prepare_COMPASS_yeo_atlas("path/to/Yeo2011_7Networks_MNI152_FreeSurferConformed1mm.nii.gz");
```

This produces `Yeo2011_7Networks_3mm.nii.gz` on the study grid using
nearest-neighbor interpolation. Cite Yeo et al. (2011), doi:10.1152/jn.00338.2011.

See the repository-level `THIRD_PARTY_NOTICES.md` for additional dependency
and attribution information.
