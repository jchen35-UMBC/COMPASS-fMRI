# Third-party software and reference resources

COMPASS-fMRI's original source code is licensed under BSD-3-Clause, but it
interoperates with external software and uses derived reference maps. Those
third-party resources are not covered by the COMPASS-fMRI BSD license and
remain subject to their own terms.

## GIFT

The Group ICA/IVA of fMRI Toolbox (GIFT) is an external runtime dependency.
GIFT itself is not redistributed in this repository. Users should obtain it
from the [TReNDS software page](https://trendscenter.org/software/gift/) or its
official distribution and comply with its accompanying terms.

## FSL standard-space atlases

The repository contains resampled maps derived from the Harvard--Oxford
cortical and subcortical probability atlases and the FSL/Diedrichsen
cerebellar probability atlas. The current
[FSL license page](https://fsl.fmrib.ox.ac.uk/fsl/docs/license.html) states
that the Harvard--Oxford and Cerebellum atlases are released under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The primary
atlas publications cited in the manuscript should also be cited when these
derived maps are used.

## Yeo 7-network atlas

Users prepare the label map from their own copy of the Yeo et al. (2011)
seven-network atlas. See `AnatomicalAtlases/README.md` for the source and steps.

## NeuroMark

NeuroMark templates are an external comparison resource and are not included
in this repository. Users performing the full external-reference analysis
must obtain the templates from their authorized source and cite the NeuroMark
publication. The portable paper package contains only COMPASS-generated
comparison summaries and merged support needed to reproduce the reported
figures.

## MATLAB

MATLAB and the required MathWorks toolboxes are proprietary external
dependencies and are not redistributed.

## FSL command-line tools

The optional dataset-specific mask-preparation stage calls `fslmaths`,
`fslstats`, and `flirt`. FSL is not redistributed. Users must install it
separately and comply with its license and the terms governing the anatomical
priors supplied to that stage.
