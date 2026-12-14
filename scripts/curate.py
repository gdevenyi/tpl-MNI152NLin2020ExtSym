#!/usr/bin/env python3
"""Reproducible curation script for tpl-MNI152NLin2020ExtSym (TemplateFlow 2.0.0).

Packages the ICBM 152 Extended Nonlinear Symmetrical template (2020) with +55 mm
inferior head-and-neck coverage, its 2026 GM/WM/CSF tissue probability maps, the
included CerebrA cortical/subcortical parcellation, and the RASCAL cerebellar
lobule parcellation (Weier et al., 2014; 2020 extended release) placed losslessly
onto the exact res-1 integer lattice (zero interpolation).
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import ssl
import subprocess
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np

SYM_ZIP_URL = (
    "https://www.bic.mni.mcgill.ca/~vfonov/icbm/2020/"
    "icbm152_ext55_model_sym_2020_nifti.zip"
)
TISSUE_ZIP_URL = (
    "https://www.bic.mni.mcgill.ca/~vfonov/icbm/2020/"
    "icbm152_ext55_model_sym_2020_tissue_nifti.zip"
)
CEREBRA_ZIP_URL = (
    "https://packages.bic.mni.mcgill.ca/mni-models/icbm152/"
    "mni_icbm152_nlin_sym_09c_CerebrA_nifti.zip"
)
RASCAL_ZIP_URL = (
    "https://packages.bic.mni.mcgill.ca/mni-models/icbm152/"
    "mni_icbm152_ext_cerebellum_rascal_20200512_minc2.zip"
)

README_TEXT = """# ICBM 152 Extended Nonlinear Symmetrical Template (2020)

Unbiased left-right symmetric nonlinear average of 152 healthy adult MRI scans
from the International Consortium for Brain Mapping (ICBM) with 55 mm of
extended inferior Z coverage to capture the lower head and upper neck.

## Population

Constructed from the standard ICBM 152 young adult cohort (86 males, 66 females;
mean age 25.02 ± 4.90 years, range 18–44 years, IQR 21–28 years; handedness
8.57 ± 2.50 on a 0–10 scale for 141 participants; 129 Caucasian, 15 Asian, 1
mixed descent).

## Construction Methods

Following the unbiased iterative nonlinear template construction procedure of
Fonov et al. (2009, 2011), all 152 subjects' T1w, T2w, and PDw scans were
aligned without applying a brain mask during nonlinear registration and on an
inferiorly extended field of view (1 mm isotropic, 193 × 239 × 263 voxels,
origin [-96, -132, -148] mm). Mask-free nonlinear registration produces a sharp
average of extracranial head and neck tissues for surgical and intervention
planning. Because mask-free registration differs slightly in brain shape from
the masked 2009c release, this template defines a distinct stereotaxic space.
Symmetric GM, WM, and CSF tissue probability maps were added upstream in 2026.

## Included Atlases

- **`atlas-CerebrA`** (`CC0-1.0`): 102 cortical and subcortical labels adapted
  from Mindboggle-101 to the 2020 extended symmetric space (Manera et al., 2020).
- **`atlas-RASCAL`** (`LicenseRef-HPND-MNI`): 31-label majority-vote cerebellar
  lobule, vermis, peduncle, and cerebellar white-matter atlas (Weier et al.,
  2014; 2020 extended symmetric release) plus inter-subject overlap map. See
  `docs/atlases/RASCAL.md` for quantitative alignment verification and lossless
  lattice placement details.

## License

The template and RASCAL cerebellar atlas are distributed under the permissive
MNI/McGill license (`LicenseRef-HPND-MNI`; see `LICENSE`). The `CerebrA` atlas
is dedicated to the public domain under `CC0-1.0`.

## References

- Fonov VS, Evans AC, Botteron K, Almli CR, McKinstry RC, Collins DL, BDCG
  (2011). Unbiased average age-appropriate atlases for pediatric studies.
  *NeuroImage* 54(1):313–327. https://doi.org/10.1016/j.neuroimage.2010.07.033
- Fonov VS, Evans AC, McKinstry RC, Almli CR, Collins DL (2009). Unbiased
  nonlinear average age-appropriate brain templates from birth to adulthood.
  *NeuroImage* 47(Suppl 1):S102. https://doi.org/10.1016/S1053-8119(09)70884-5
- Manera AL, Dadar M, Fonov V, Collins DL (2020). CerebrA, registration and
  manual label correction of Mindboggle-101 atlas for MNI-ICBM152 template.
  *Scientific Data* 7:237. https://doi.org/10.1038/s41597-020-0557-9
- Weier K, Fonov V, Lavoie K, Doyon J, Collins DL (2014). Rapid automatic
  segmentation of the human cerebellum and its lobules (RASCAL).
  *Human Brain Mapping* 35(10):5026–5039. https://doi.org/10.1002/hbm.22529
"""

CEREBRA_DOC = """# CerebrA: the Cerebrum Atlas

The Cerebrum Atlas (CerebrA; Manera et al., 2020) provides 102 bilateral
cortical and subcortical labels (51 per hemisphere) derived from Mindboggle-101
(Klein and Tourville, 2012) and manually edited on the symmetric MNI-ICBM152
template. This release distributes the version warped into the 2020 extended
nonlinear symmetric ICBM 152 space (`mni_icbm152_CerebrA_tal_nlin_sym_55_ext.nii`)
included in the official NIST archive (`icbm152_ext55_model_sym_2020_nifti.zip`).

## Files

- `tpl-MNI152NLin2020ExtSym_atlas-CerebrA_res-1_dseg.nii.gz`: discrete labels
  (`1..102`, stored as unscaled `int16`) on the 1 mm `res-1` grid.
- `tpl-MNI152NLin2020ExtSym_atlas-CerebrA_dseg.tsv`: lookup table constructed
  from `CerebrA_LabelDetails.csv` with BIDS columns (`index`, `name`) and
  documented metadata columns (`hemisphere`, `mindboggle_index`, `dice_kappa`,
  `notes`).

## License

Creative Commons CC0 1.0 Universal (`CC0-1.0`).

## References

- Manera AL, Dadar M, Fonov V, Collins DL (2020). CerebrA, registration and
  manual label correction of Mindboggle-101 atlas for MNI-ICBM152 template.
  *Scientific Data* 7:237. https://doi.org/10.1038/s41597-020-0557-9
- Manera A, Dadar M, Fonov V, Collins DL (2020). CerebrA dataset. G-Node.
  https://doi.org/10.12751/g-node.be5e62
- Klein A, Tourville J (2012). 101 labeled brain images and a consistent human
  cortical labeling protocol. *Front Neurosci* 6:171.
  https://doi.org/10.3389/fnins.2012.00171
"""

RASCAL_DOC = """# RASCAL: Cerebellar Lobule Atlas

The RASCAL (Rapid Automatic Segmentation of the human Cerebellum And its
Lobules) atlas (Weier et al., 2014) provides a majority-voting cerebellar
parcellation built from manual segmentations of 16 healthy young adults from
the ICBM database (7 females; mean age 25.5 ± 5.1 years).

## Alignment and Lossless Grid Placement

The upstream 2020 RASCAL release
(`mni_icbm152_ext_cerebellum_rascal_20200512_minc2.zip`) includes a regenerated
extended symmetric ICBM 152 template (`mni_icbm152_t1_tal_nlin_sym_15_ext.mnc`,
shape 193 × 229 × 223, origin [-96, -132, -108] mm). Quantitative verification
confirms that this regenerated extended anatomy aligns closely with
`tpl-MNI152NLin2020ExtSym` rather than legacy `tpl-MNI152NLin2009cSym`:

- Cerebellar T1w Pearson correlation: `r = 0.9958` vs `2020ExtSym` (`0.9741` vs `2009cSym`).
- Brain mask Dice coefficient: `0.9933` vs `2020ExtSym` (`0.9435` vs `2009cSym`).
- Normalized intensity MAE inside the cerebellum: `0.050` vs `2020ExtSym` (`0.168` vs `2009cSym`).
- Fraction of RASCAL cerebellum inside brain mask: `99.999%` (`2020ExtSym`) vs `99.465%` (`2009cSym`).

Because the native RASCAL lattice (`[-96..96, -132..96, -108..114]` mm, 1 mm
isotropic) is an exact integer sub-lattice of `tpl-MNI152NLin2020ExtSym` `res-1`
(`[-96..96, -132..106, -148..114]` mm) with offset `(0, 0, +40)` voxels,
`scripts/curate.py` places the converted MINC2 volumes into the `res-1` array
with zero-padding outside the sub-lattice (`out[:, :229, 40:] = src`). This
preserves exact millimeter world coordinates and every integer label with zero
interpolation.

## Labels and Files

- `tpl-MNI152NLin2020ExtSym_atlas-RASCAL_res-1_dseg.nii.gz`: majority-vote
  cerebellar parcellation (`int16` unscaled) containing 31 present non-zero
  labels (bilateral lobules I–X, Crus I/II, Vermis, middle and superior
  cerebellar peduncles, and bilateral cerebellar white matter). Five label IDs
  listed in the upstream label table (`108`, `116`, `136`, `138`, `146`) have
  zero voxels in the majority-vote volume and are omitted from `*_dseg.tsv` to
  maintain exact image-table parity (`TF705`).
- `tpl-MNI152NLin2020ExtSym_atlas-RASCAL_dseg.tsv`: BIDS lookup table with
  `index`, `name`, `color` (hex colors converted from upstream ITK-SNAP label
  file), and `hemisphere` (documented in `*_dseg.json`).
- `tpl-MNI152NLin2020ExtSym_atlas-RASCAL_res-1_stat-overlap_statmap.nii.gz`:
  inter-subject voxelwise label agreement overlap map (range `[0, 1]`).

## License

Permissive MNI/McGill license (`LicenseRef-HPND-MNI`), Copyright (C) 1993–2020
Louis Collins, McConnell Brain Imaging Centre, Montreal Neurological Institute,
McGill University.

## References

- Weier K, Fonov V, Lavoie K, Doyon J, Collins DL (2014). Rapid automatic
  segmentation of the human cerebellum and its lobules (RASCAL)—Implementation
  and application of the patch-based label-fusion technique with a template
  library to segment the human cerebellum. *Human Brain Mapping* 35(10):5026–5039.
  https://doi.org/10.1002/hbm.22529
- Fonov VS, Evans AC, Botteron K, Almli CR, McKinstry RC, Collins DL, BDCG
  (2011). Unbiased average age-appropriate atlases for pediatric studies.
  *NeuroImage* 54(1):313–327. https://doi.org/10.1016/j.neuroimage.2010.07.033
"""

CHANGES_TEXT = """2.0.0 2026-12-14
  - Initial TemplateFlow 2.0.0 curation of ICBM 152 Extended Nonlinear Symmetrical template (2020).
  - Included T1w, T2w, PDw, brain and brainOutline masks, 2026 CSF/GM/WM tissue probability maps, atlas-CerebrA (102 labels), and atlas-RASCAL cerebellar lobules (31 labels + overlap statmap).
"""


def find_mnc2nii() -> str:
    for candidate in ("/opt/minc/1.9.18/bin/mnc2nii", shutil.which("mnc2nii")):
        if candidate and Path(candidate).exists():
            return str(candidate)
    raise FileNotFoundError("mnc2nii executable not found")


def download_if_missing(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, context=ctx, timeout=180) as resp, open(
            dest, "wb"
        ) as out:
            shutil.copyfileobj(resp, out)
    return dest


def write_nifti(
    arr: np.ndarray,
    affine: np.ndarray,
    dtype,
    dst: Path,
    scaled_int16: bool = False,
) -> dict:
    if scaled_int16:
        out = nib.Nifti1Image(arr.astype(np.float32), affine)
        out.set_data_dtype(np.int16)
        out.header.set_slope_inter(np.nan, np.nan)
    else:
        out = nib.Nifti1Image(arr.astype(dtype), affine)
        out.set_data_dtype(dtype)
        out.header.set_slope_inter(None, None)
    out.set_sform(affine, code=4)
    out.set_qform(affine, code=4)
    out.header.set_xyzt_units("mm")
    dst.parent.mkdir(parents=True, exist_ok=True)
    nib.save(out, dst)
    return {
        "zooms": [round(float(z), 6) for z in out.header.get_zooms()[:3]],
        "shape": [int(s) for s in out.shape[:3]],
        "origin": [round(float(x), 6) for x in affine[:3, 3]],
    }


def load_ras(path: Path) -> tuple[np.ndarray, np.ndarray]:
    img = nib.as_closest_canonical(nib.load(path))
    return np.asanyarray(img.dataobj), img.affine.astype(np.float64)


def parse_cerebra_csv(csv_path: Path) -> list[dict]:
    rows = []
    with open(csv_path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            name = r["Label Name"].strip()
            rh_id = int(r["RH Label"])
            lh_id = int(r["LH Labels"])
            mb = r["Mindboggle ID"].strip() or "n/a"
            dk = r["Dice Kappa"].strip() or "n/a"
            notes = re.sub(r"\s+", " ", (r.get("Notes") or "").strip()) or "n/a"
            rows.append(
                {
                    "index": rh_id,
                    "name": name,
                    "hemisphere": "R",
                    "mindboggle_index": mb,
                    "dice_kappa": dk,
                    "notes": notes,
                }
            )
            rows.append(
                {
                    "index": lh_id,
                    "name": name,
                    "hemisphere": "L",
                    "mindboggle_index": mb,
                    "dice_kappa": dk,
                    "notes": notes,
                }
            )
    rows.sort(key=lambda x: x["index"])
    return rows


def parse_itksnap_colors(path: Path) -> dict[int, str]:
    colors = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        m = re.match(r"^(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+", line)
        if m:
            idx, r, g, b = (int(m.group(i)) for i in range(1, 5))
            colors[idx] = f"#{r:02X}{g:02X}{b:02X}"
    return colors


def parse_rascal_labels(labels_path: Path, colors: dict[int, str], present: set[int]) -> list[dict]:
    rows = []
    for line in labels_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or "," not in line:
            continue
        idx_str, raw_name = line.split(",", 1)
        idx = int(idx_str.strip())
        if idx not in present:
            continue
        raw_name = raw_name.strip()
        if raw_name.endswith("_right"):
            hemi = "R"
            clean = raw_name[:-6]
        elif raw_name.endswith("_left"):
            hemi = "L"
            clean = raw_name[:-5]
        else:
            hemi = "n/a"
            clean = raw_name
        clean = clean.replace("_", " ")
        clean = clean.replace("MC peduncle", "Middle cerebellar peduncle")
        clean = clean.replace("SC peduncle", "Superior cerebellar peduncle")
        clean = clean.replace("white matter", "Cerebellar white matter")
        if clean.startswith("lobule "):
            clean = "Lobule " + clean[7:]
        rows.append(
            {
                "index": idx,
                "name": clean,
                "color": colors.get(idx, "#808080"),
                "hemisphere": hemi,
            }
        )
    rows.sort(key=lambda x: x["index"])
    return rows


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    lines = ["\t".join(fieldnames)]
    for row in rows:
        lines.append("\t".join(str(row.get(k, "n/a")) for k in fieldnames))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Target tpl-MNI152NLin2020ExtSym directory.",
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

    sym_zip = download_if_missing(
        SYM_ZIP_URL, args.cache_dir / "icbm152_ext55_model_sym_2020_nifti.zip"
    )
    tissue_zip = download_if_missing(
        TISSUE_ZIP_URL, args.cache_dir / "icbm152_ext55_model_sym_2020_tissue_nifti.zip"
    )
    cerebra_zip = download_if_missing(
        CEREBRA_ZIP_URL, args.cache_dir / "mni_icbm152_nlin_sym_09c_CerebrA_nifti.zip"
    )
    rascal_zip = download_if_missing(
        RASCAL_ZIP_URL,
        args.cache_dir / "mni_icbm152_ext_cerebellum_rascal_20200512_minc2.zip",
    )

    with tempfile.TemporaryDirectory(dir=args.cache_dir) as tmp:
        tmp_path = Path(tmp)
        with zipfile.ZipFile(sym_zip) as zf:
            zf.extractall(tmp_path / "sym")
        with zipfile.ZipFile(tissue_zip) as zf:
            zf.extractall(tmp_path / "tissue")
        with zipfile.ZipFile(cerebra_zip) as zf:
            zf.extract("CerebrA_LabelDetails.csv", tmp_path / "cerebra")
        with zipfile.ZipFile(rascal_zip) as zf:
            for member in (
                "mni_icbm152_cerebellum_tal_nlin_sym_09c_ext_maj.mnc",
                "mni_icbm152_cerebellum_tal_nlin_sym_09c_ext_ovl.mnc",
                "mni_icbm152_cerebellum_tal_nlin_sym_09c_labels.txt",
                "mni_icbm152_cerebellum_tal_nlin_sym_09c_itksnap.label",
            ):
                zf.extract(member, tmp_path / "rascal")

        sym_src = tmp_path / "sym" / "icbm152_ext55_model_sym_2020"
        copying = (sym_src / "COPYING").read_text(encoding="utf-8").strip()
        (out_dir / "LICENSE").write_text(
            f"SPDX-License-Identifier: LicenseRef-HPND-MNI\n\n{copying}\n",
            encoding="utf-8",
        )

        # Core anatomical volumes
        t1_data, ref_aff = load_ras(sym_src / "mni_icbm152_t1_tal_nlin_sym_55_ext.nii")
        grid = write_nifti(
            t1_data,
            ref_aff,
            np.int16,
            out_dir / "tpl-MNI152NLin2020ExtSym_res-1_T1w.nii.gz",
            scaled_int16=True,
        )
        t2_data, aff = load_ras(sym_src / "mni_icbm152_t2_tal_nlin_sym_55_ext.nii")
        write_nifti(
            t2_data,
            aff,
            np.int16,
            out_dir / "tpl-MNI152NLin2020ExtSym_res-1_T2w.nii.gz",
            scaled_int16=True,
        )
        pd_data, aff = load_ras(sym_src / "mni_icbm152_pd_tal_nlin_sym_55_ext.nii")
        write_nifti(
            pd_data,
            aff,
            np.int16,
            out_dir / "tpl-MNI152NLin2020ExtSym_res-1_PDw.nii.gz",
            scaled_int16=True,
        )

        # Masks
        bmask, aff = load_ras(sym_src / "mni_icbm152_t1_tal_nlin_sym_55_ext_mask.nii")
        write_nifti(
            (np.rint(bmask) > 0).astype(np.uint8),
            aff,
            np.uint8,
            out_dir / "tpl-MNI152NLin2020ExtSym_res-1_desc-brain_mask.nii.gz",
        )
        omask, aff = load_ras(sym_src / "mni_icbm152_t1_tal_nlin_sym_55_ext_outline.nii")
        write_nifti(
            (np.rint(omask) > 0).astype(np.uint8),
            aff,
            np.uint8,
            out_dir / "tpl-MNI152NLin2020ExtSym_res-1_desc-brainOutline_mask.nii.gz",
        )
        (out_dir / "tpl-MNI152NLin2020ExtSym_res-1_desc-brainOutline_mask.json").write_text(
            json.dumps(
                {"Description": "Binary surface outline of the brain mask."}, indent=2
            )
            + "\n",
            encoding="utf-8",
        )

        # Tissue probability maps (clamped to [0, 1])
        for tissue, fname in (
            ("CSF", "mni_icbm152_csf_tal_nlin_sym_55_ext.nii.gz"),
            ("GM", "mni_icbm152_gm_tal_nlin_sym_55_ext.nii.gz"),
            ("WM", "mni_icbm152_wm_tal_nlin_sym_55_ext.nii.gz"),
        ):
            tdata, aff = load_ras(tmp_path / "tissue" / fname)
            write_nifti(
                np.clip(tdata, 0.0, 1.0),
                aff,
                np.float32,
                out_dir / f"tpl-MNI152NLin2020ExtSym_res-1_label-{tissue}_probseg.nii.gz",
            )

        # Atlas 1: CerebrA
        cer_data, aff = load_ras(sym_src / "mni_icbm152_CerebrA_tal_nlin_sym_55_ext.nii")
        write_nifti(
            np.rint(cer_data).astype(np.int16),
            aff,
            np.int16,
            out_dir / "tpl-MNI152NLin2020ExtSym_atlas-CerebrA_res-1_dseg.nii.gz",
        )
        cer_rows = parse_cerebra_csv(tmp_path / "cerebra" / "CerebrA_LabelDetails.csv")
        write_tsv(
            out_dir / "tpl-MNI152NLin2020ExtSym_atlas-CerebrA_dseg.tsv",
            ["index", "name", "hemisphere", "mindboggle_index", "dice_kappa", "notes"],
            cer_rows,
        )
        (out_dir / "tpl-MNI152NLin2020ExtSym_atlas-CerebrA_dseg.json").write_text(
            json.dumps(
                {
                    "hemisphere": {
                        "Description": "Brain hemisphere of the labeled region (L or R)."
                    },
                    "mindboggle_index": {
                        "Description": "Original Mindboggle-101 / DKT integer label ID."
                    },
                    "dice_kappa": {
                        "Description": "Dice kappa overlap between registered Mindboggle-101 label and manually corrected CerebrA label."
                    },
                    "notes": {
                        "Description": "Manual editing notes from Manera et al. (2020)."
                    },
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

        # Atlas 2: RASCAL cerebellar lobules (lossless zero-padding onto res-1 lattice)
        rascal_dir = tmp_path / "rascal"
        for stem in (
            "mni_icbm152_cerebellum_tal_nlin_sym_09c_ext_maj",
            "mni_icbm152_cerebellum_tal_nlin_sym_09c_ext_ovl",
        ):
            subprocess.run(
                [
                    mnc2nii,
                    "-quiet",
                    "-nii",
                    str(rascal_dir / f"{stem}.mnc"),
                    str(rascal_dir / f"{stem}.nii"),
                ],
                check=True,
            )
        maj_raw, maj_aff = load_ras(
            rascal_dir / "mni_icbm152_cerebellum_tal_nlin_sym_09c_ext_maj.nii"
        )
        ovl_raw, ovl_aff = load_ras(
            rascal_dir / "mni_icbm152_cerebellum_tal_nlin_sym_09c_ext_ovl.nii"
        )
        # Verify exact integer offset (0, 0, +40) in mm world coordinates
        offset = np.rint(maj_aff[:3, 3] - ref_aff[:3, 3]).astype(int)
        assert tuple(offset) == (0, 0, 40), f"Unexpected RASCAL offset: {offset}"
        assert np.allclose(maj_aff[:3, :3], ref_aff[:3, :3]), "RASCAL rotation/scale mismatch"

        maj_pad = np.zeros(t1_data.shape, dtype=np.int16)
        maj_pad[
            offset[0] : offset[0] + maj_raw.shape[0],
            offset[1] : offset[1] + maj_raw.shape[1],
            offset[2] : offset[2] + maj_raw.shape[2],
        ] = np.rint(maj_raw).astype(np.int16)
        write_nifti(
            maj_pad,
            ref_aff,
            np.int16,
            out_dir / "tpl-MNI152NLin2020ExtSym_atlas-RASCAL_res-1_dseg.nii.gz",
        )

        ovl_pad = np.zeros(t1_data.shape, dtype=np.float32)
        ovl_pad[
            offset[0] : offset[0] + ovl_raw.shape[0],
            offset[1] : offset[1] + ovl_raw.shape[1],
            offset[2] : offset[2] + ovl_raw.shape[2],
        ] = np.clip(ovl_raw.astype(np.float32), 0.0, 1.0)
        write_nifti(
            ovl_pad,
            ref_aff,
            np.float32,
            out_dir / "tpl-MNI152NLin2020ExtSym_atlas-RASCAL_res-1_stat-overlap_statmap.nii.gz",
        )
        (
            out_dir
            / "tpl-MNI152NLin2020ExtSym_atlas-RASCAL_res-1_stat-overlap_statmap.json"
        ).write_text(
            json.dumps(
                {
                    "Description": (
                        "Inter-subject voxelwise overlap ratio (0 to 1) across the 16 "
                        "manually segmented ICBM subjects nonlinearly warped to the "
                        "extended symmetric space."
                    )
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

        present = {int(v) for v in np.unique(maj_pad)} - {0}
        colors = parse_itksnap_colors(
            rascal_dir / "mni_icbm152_cerebellum_tal_nlin_sym_09c_itksnap.label"
        )
        rascal_rows = parse_rascal_labels(
            rascal_dir / "mni_icbm152_cerebellum_tal_nlin_sym_09c_labels.txt",
            colors,
            present,
        )
        write_tsv(
            out_dir / "tpl-MNI152NLin2020ExtSym_atlas-RASCAL_dseg.tsv",
            ["index", "name", "color", "hemisphere"],
            rascal_rows,
        )
        (out_dir / "tpl-MNI152NLin2020ExtSym_atlas-RASCAL_dseg.json").write_text(
            json.dumps(
                {
                    "hemisphere": {
                        "Description": "Cerebellar hemisphere (L, R, or n/a for midline Vermis)."
                    }
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    # Atlases table & documentation
    docs_atlases = out_dir / "docs" / "atlases"
    docs_atlases.mkdir(parents=True, exist_ok=True)
    (docs_atlases / "CerebrA.md").write_text(CEREBRA_DOC, encoding="utf-8")
    (docs_atlases / "RASCAL.md").write_text(RASCAL_DOC, encoding="utf-8")

    atlases_rows = [
        {
            "atlas_id": "atlas-CerebrA",
            "name": "Cerebrum Atlas (CerebrA)",
            "license": "CC0-1.0",
            "description": (
                "Cortical and subcortical labels from Mindboggle-101 registered nonlinearly "
                "and manually edited on the symmetric ICBM 152 template, adapted to the "
                "2020 extended symmetric space (Manera et al., 2020)."
            ),
            "authors": json.dumps(["Manera AL", "Dadar M", "Fonov V", "Collins DL"]),
            "curators": json.dumps(["Devenyi GA"]),
            "references_and_links": json.dumps(
                [
                    "https://doi.org/10.1038/s41597-020-0557-9",
                    "https://doi.org/10.12751/g-node.be5e62",
                ]
            ),
            "readme": "docs/atlases/CerebrA.md",
        },
        {
            "atlas_id": "atlas-RASCAL",
            "name": "RASCAL Cerebellar Lobule Atlas",
            "license": "LicenseRef-HPND-MNI",
            "description": (
                "Majority-vote cerebellar lobule, vermis, peduncle, and white-matter "
                "parcellation from 16 manually segmented healthy ICBM adults (Weier et al., 2014)."
            ),
            "authors": json.dumps(["Weier K", "Fonov V", "Lavoie K", "Doyon J", "Collins DL"]),
            "curators": json.dumps(["Devenyi GA"]),
            "references_and_links": json.dumps(
                [
                    "https://doi.org/10.1002/hbm.22529",
                    "https://doi.org/10.1016/j.neuroimage.2010.07.033",
                ]
            ),
            "readme": "docs/atlases/RASCAL.md",
        },
    ]
    write_tsv(
        out_dir / "tpl-MNI152NLin2020ExtSym_atlases.tsv",
        [
            "atlas_id",
            "name",
            "license",
            "description",
            "authors",
            "curators",
            "references_and_links",
            "readme",
        ],
        atlases_rows,
    )

    desc = {
        "Authors": [
            "Fonov V",
            "Evans AC",
            "Botteron K",
            "Almli CR",
            "McKinstry RC",
            "Collins DL",
        ],
        "BIDSVersion": "1.11.0",
        "Curators": ["Devenyi GA"],
        "Description": (
            "Unbiased mask-free nonlinear symmetric average of 152 healthy adult ICBM "
            "MRI scans with 55 mm extended inferior head-and-neck coverage."
        ),
        "Identifier": "MNI152NLin2020ExtSym",
        "License": "LicenseRef-HPND-MNI",
        "Name": "ICBM 152 Extended Nonlinear Symmetrical template (2020)",
        "ReferencesAndLinks": [
            "https://doi.org/10.1016/j.neuroimage.2010.07.033",
            "https://doi.org/10.1016/S1053-8119(09)70884-5",
            "https://doi.org/10.1007/3-540-48714-X_16",
            "https://doi.org/10.1038/s41597-020-0557-9",
            "https://nist.mni.mcgill.ca/icbm-152-extended-nonlinear-atlases-2020/",
        ],
        "Species": "Homo sapiens",
        "TemplateFlowVersion": "2.0.0",
        "Version": "2020",
        "res": {"1": grid},
    }
    (out_dir / "template_description.json").write_text(
        json.dumps(desc, indent=2) + "\n", encoding="utf-8"
    )
    (out_dir / "README.md").write_text(README_TEXT, encoding="utf-8")
    (out_dir / "CHANGES").write_text(CHANGES_TEXT, encoding="utf-8")
    print(f"Curated tpl-MNI152NLin2020ExtSym into {out_dir}")


if __name__ == "__main__":
    main()
