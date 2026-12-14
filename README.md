# MNI-FTD Templates

Unbiased nonlinear average T1-weighted MRI templates, brain masks, and tissue
probability maps for frontotemporal dementia (FTD) variants and age-matched
healthy controls in MNI stereotaxic space (Dadar et al., 2021).

## Population and Cohorts

Templates were generated from baseline T1-weighted 3T MRI scans of 269
participants from the Frontotemporal Lobar Degeneration Neuroimaging Initiative
(FTLDNI):

- `cohort-1` (`MNI-CN133`): 133 age-matched healthy controls (77M/56F, age 63.94 ± 7.56 years, education 17.62 ± 1.86 years).
- `cohort-2` (`MNI-FTD136`): 136 FTD patients combining all three clinical variants (79M/57F, weighted mean age 63.34 ± 7.05 years).
- `cohort-3` (`MNI-bvFTD70`): 70 behavioral variant FTD patients (44M/26F, age 61.71 ± 6.25 years, education 15.77 ± 3.31 years).
- `cohort-4` (`MNI-svFTD36`): 36 semantic variant FTD patients (20M/16F, age 62.82 ± 6.26 years, education 17.26 ± 3.05 years).
- `cohort-5` (`MNI-pnfaFTD30`): 30 progressive nonfluent aphasia FTD patients (15M/15F, age 67.76 ± 7.78 years, education 16.03 ± 2.88 years).

Because Table 1 of Dadar et al. (2021) reports mean and standard deviation
rather than minimum and maximum ages per cohort, `template_description.json`
stores each cohort's published mean age as `[mean, mean]`.

## Construction Methods

All baseline T1w images underwent non-local means denoising, N3 intensity
non-uniformity correction, intensity normalization (0–100), linear stereotaxic
registration to MNI-ICBM152 space (1 mm isotropic, 193 × 229 × 193 voxels,
origin [-96, -132, -78] mm), and brain extraction. Unbiased groupwise average
templates were constructed for each cohort via iterative hierarchical nonlinear
registration (ANIMAL, reducing step size until convergence) using the NIST
`build_average_model` framework (Fonov et al., 2011). Tissue probability maps
(CSF, GM, WM) were averaged across subjects after applying the recovered
nonlinear transformations.

## Files and Curation Notes

Each `cohort-<N>/` directory provides:

- `tpl-MNIFTD_cohort-<N>_res-1_T1w.nii.gz`: unbiased average T1w template.
- `tpl-MNIFTD_cohort-<N>_res-1_desc-brain_mask.nii.gz`: binary brain mask (`uint8`).
- `tpl-MNIFTD_cohort-<N>_res-1_label-{CSF,GM,WM}_probseg.nii.gz`: tissue probability maps in `[0, 1]`.

All MINC2 volumes from the immutable G-Node GIN DOI archive
(`10.12751/g-node.io75u3`) and cohort brain masks from the same CC0-1.0 GIN
repository (`Files/MNI_*_Mask.mnc`) were converted to RAS+ compressed NIfTI
(`.nii.gz`) with `mnc2nii` and sanitized for TemplateFlow 2.0.0 via
`scripts/curate.py`. Non-GIFTI `.ply` surface meshes and MINC `.xfm` nonlinear
grids from the upstream repository are not included in this volumetric release.

## License

Creative Commons CC0 1.0 Universal Public Domain Dedication (`CC0-1.0`).

## References

- Dadar M, Manera AL, Fonov VS, Ducharme S, Collins DL (2021). MNI-FTD
  templates, unbiased average templates of frontotemporal dementia variants.
  *Scientific Data* 8:222. https://doi.org/10.1038/s41597-021-01007-5
- Dadar M, Manera A, Fonov V, Ducharme S, Collins DL (2020). MNI-FTD
  Templates, Unbiased Average Templates of Frontotemporal Dementia Variants.
  G-Node. https://doi.org/10.12751/g-node.io75u3
