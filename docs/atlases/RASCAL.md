# RASCAL: Cerebellar Lobule Atlas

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
