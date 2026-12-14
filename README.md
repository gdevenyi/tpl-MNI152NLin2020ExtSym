# ICBM 152 Extended Nonlinear Symmetrical Template (2020)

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
