#!/usr/bin/env python3
"""Reproducible curation script for tpl-MNIFTD (TemplateFlow 2.0.0).

Downloads canonical upstream MNI-FTD templates and tissue probability maps from the
immutable G-Node GIN DOI archive (https://doi.org/10.12751/g-node.io75u3, CC0-1.0)
and cohort brain masks from the same CC0-1.0 GIN repository, converts all MINC2
volumes to RAS+ compressed NIfTI (.nii.gz) with consistent sform/qform (MNI_152),
and writes all TemplateFlow 2.0.0 metadata files.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np

GIN_DOI_ZIP_URL = (
    "https://doi.gin.g-node.org/10.12751/g-node.io75u3/10.12751_g-node.io75u3.zip"
)
GIN_RAW_FILES_BASE = (
    "https://gin.g-node.org/anamanera/MNI-FTD_Templates/raw/master/Files"
)

COHORTS = [
    {
        "id": "1",
        "prefix": "MNI_CN133",
        "name": "CN133 (age-matched healthy controls, mean 63.94 +/- 7.56 y)",
        "age": [63.94, 63.94],
        "units": "years",
        "samplesize": 133,
        "sex": "77M/56F",
    },
    {
        "id": "2",
        "prefix": "MNI_FTD136",
        "name": "FTD136 (all frontotemporal dementia, mean 63.34 +/- 7.05 y)",
        "age": [63.34, 63.34],
        "units": "years",
        "samplesize": 136,
        "sex": "79M/57F",
    },
    {
        "id": "3",
        "prefix": "MNI_BV70",
        "name": "bvFTD70 (behavioral variant FTD, mean 61.71 +/- 6.25 y)",
        "age": [61.71, 61.71],
        "units": "years",
        "samplesize": 70,
        "sex": "44M/26F",
    },
    {
        "id": "4",
        "prefix": "MNI_SV36",
        "name": "svFTD36 (semantic variant FTD, mean 62.82 +/- 6.26 y)",
        "age": [62.82, 62.82],
        "units": "years",
        "samplesize": 36,
        "sex": "20M/16F",
    },
    {
        "id": "5",
        "prefix": "MNI_PNFA30",
        "name": "pnfaFTD30 (progressive nonfluent aphasia FTD, mean 67.76 +/- 7.78 y)",
        "age": [67.76, 67.76],
        "units": "years",
        "samplesize": 30,
        "sex": "15M/15F",
    },
]

README_TEXT = """# MNI-FTD Templates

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
"""

CHANGES_TEXT = """2.0.0 2026-12-14
  - Initial TemplateFlow 2.0.0 curation of MNI-FTD templates (5 cohorts: CN133, FTD136, bvFTD70, svFTD36, pnfaFTD30).
  - Converted canonical MINC2 T1w templates, CSF/GM/WM tissue probability maps (DOI 10.12751/g-node.io75u3), and cohort brain masks (GIN Files/) to RAS+ compressed NIfTI (.nii.gz).
"""


def find_mnc2nii() -> str:
    for candidate in ("/opt/minc/1.9.18/bin/mnc2nii", shutil.which("mnc2nii")):
        if candidate and Path(candidate).exists():
            return str(candidate)
    raise FileNotFoundError("mnc2nii executable not found")


def download_if_missing(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
            shutil.copyfileobj(resp, out)
    return dest


def save_clean_nifti(
    src_mnc: Path,
    dst_nii_gz: Path,
    kind: str,
    mnc2nii: str,
    workdir: Path,
) -> dict:
    tmp_nii = workdir / f"{src_mnc.stem}.nii"
    subprocess.run([mnc2nii, "-quiet", "-nii", str(src_mnc), str(tmp_nii)], check=True)
    img = nib.as_closest_canonical(nib.load(tmp_nii))
    affine = img.affine.astype(np.float64)
    data = np.asanyarray(img.dataobj)

    if kind == "mask":
        arr = (np.rint(data) > 0).astype(np.uint8)
        out = nib.Nifti1Image(arr, affine)
        out.set_data_dtype(np.uint8)
        out.header.set_slope_inter(None, None)
    elif kind == "probseg":
        arr = np.clip(data.astype(np.float32), 0.0, 1.0)
        out = nib.Nifti1Image(arr, affine)
        out.set_data_dtype(np.float32)
        out.header.set_slope_inter(None, None)
    elif kind == "anat":
        arr = data.astype(np.float32)
        out = nib.Nifti1Image(arr, affine)
        out.set_data_dtype(np.int16)
        out.header.set_slope_inter(np.nan, np.nan)
    else:
        raise ValueError(f"Unknown kind: {kind}")

    out.set_sform(affine, code=4)
    out.set_qform(affine, code=4)
    out.header.set_xyzt_units("mm")
    dst_nii_gz.parent.mkdir(parents=True, exist_ok=True)
    nib.save(out, dst_nii_gz)
    return {
        "zooms": [round(float(z), 6) for z in out.header.get_zooms()[:3]],
        "shape": [int(s) for s in out.shape[:3]],
        "origin": [round(float(x), 6) for x in affine[:3, 3]],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Target tpl-MNIFTD directory.",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path.cwd() / ".cache",
        help="Directory to cache upstream downloads.",
    )
    args = parser.parse_args()

    out_dir = args.output_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    mnc2nii = find_mnc2nii()

    doi_zip = download_if_missing(
        GIN_DOI_ZIP_URL, args.cache_dir / "10.12751_g-node.io75u3.zip"
    )
    mask_dir = args.cache_dir / "mniftd_masks"
    for c in COHORTS:
        mask_name = f"{c['prefix']}_Mask.mnc"
        download_if_missing(f"{GIN_RAW_FILES_BASE}/{mask_name}", mask_dir / mask_name)

    with tempfile.TemporaryDirectory(dir=args.cache_dir) as tmp:
        tmp_path = Path(tmp)
        extract_dir = tmp_path / "doi"
        with zipfile.ZipFile(doi_zip) as zf:
            zf.extractall(extract_dir)

        cc0_text = (extract_dir / "LICENSE").read_text(encoding="utf-8").strip()
        (out_dir / "LICENSE").write_text(
            f"SPDX-License-Identifier: CC0-1.0\n\n{cc0_text}\n", encoding="utf-8"
        )

        grid = None
        for c in COHORTS:
            cid = c["id"]
            prefix = c["prefix"]
            cdir = out_dir / f"cohort-{cid}"
            cdir.mkdir(parents=True, exist_ok=True)

            g = save_clean_nifti(
                extract_dir / "MNI-FTD templates" / f"{prefix}.mnc",
                cdir / f"tpl-MNIFTD_cohort-{cid}_res-1_T1w.nii.gz",
                kind="anat",
                mnc2nii=mnc2nii,
                workdir=tmp_path,
            )
            if grid is None:
                grid = g

            save_clean_nifti(
                mask_dir / f"{prefix}_Mask.mnc",
                cdir / f"tpl-MNIFTD_cohort-{cid}_res-1_desc-brain_mask.nii.gz",
                kind="mask",
                mnc2nii=mnc2nii,
                workdir=tmp_path,
            )

            for tissue in ("CSF", "GM", "WM"):
                save_clean_nifti(
                    extract_dir
                    / "MNI-FTD_Templates_Tissue-Classification"
                    / f"{prefix}_{tissue}.mnc",
                    cdir / f"tpl-MNIFTD_cohort-{cid}_res-1_label-{tissue}_probseg.nii.gz",
                    kind="probseg",
                    mnc2nii=mnc2nii,
                    workdir=tmp_path,
                )

    desc = {
        "Authors": [
            "Dadar M",
            "Manera AL",
            "Fonov VS",
            "Ducharme S",
            "Collins DL",
        ],
        "BIDSVersion": "1.11.0",
        "Curators": ["Devenyi GA"],
        "Description": (
            "Unbiased average T1w templates, brain masks, and tissue probability maps "
            "for frontotemporal dementia variants (bvFTD, svFTD, pnfaFTD) and age-matched "
            "healthy controls from FTLDNI."
        ),
        "Identifier": "MNIFTD",
        "License": "CC0-1.0",
        "Name": "MNI-FTD Templates: Unbiased Average Templates of Frontotemporal Dementia Variants",
        "ReferencesAndLinks": [
            "https://doi.org/10.1038/s41597-021-01007-5",
            "https://doi.org/10.12751/g-node.io75u3",
            "https://nist.mni.mcgill.ca/mni-ftd-templates/",
            "https://gin.g-node.org/anamanera/MNI-FTD_Templates",
        ],
        "Species": "Homo sapiens",
        "TemplateFlowVersion": "2.0.0",
        "Version": "1.0",
        "cohort": {
            c["id"]: {
                "age": c["age"],
                "name": c["name"],
                "samplesize": c["samplesize"],
                "sex": c["sex"],
                "units": c["units"],
            }
            for c in COHORTS
        },
        "res": {"1": grid},
    }
    (out_dir / "template_description.json").write_text(
        json.dumps(desc, indent=2) + "\n", encoding="utf-8"
    )
    (out_dir / "README.md").write_text(README_TEXT, encoding="utf-8")
    (out_dir / "CHANGES").write_text(CHANGES_TEXT, encoding="utf-8")
    print(f"Curated tpl-MNIFTD into {out_dir}")


if __name__ == "__main__":
    main()
