# CerebrA: the Cerebrum Atlas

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
