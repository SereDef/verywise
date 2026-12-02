# Changelog

## verywise 1.3.9

- **We’ve got linear models!** The new
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  fits a vertex-wise *single-level* linear model. See
  `vignette("08-run-vw-lm")`.
- [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  takes a `pvalue_method` argument: p-values use the *exact* residual
  degrees of freedom by default (`"t"`), with the Barnard-Rubin
  adjustment when pooling imputed datasets, or the `"t-as-z"` normal
  approximation used elsewhere in `verywise`.
- The `<hemi>.<measure>.model.summary.yml` output now records the
  observation `weights` used in the fit (their source, and their
  effective sum and range). Added to
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
  [`run_vw_lmm2()`](https://seredef.github.io/verywise/reference/run_vw_lmm2.md)
  and
  [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md).
- [`single_lmm()`](https://seredef.github.io/verywise/reference/single_lmm.md)
  gained a `cov_eff` argument, so its output now has the same shape as
  [`refit_lmm()`](https://seredef.github.io/verywise/reference/refit_lmm.md).
- `verbose = FALSE` now also silences the model estimates summary.
- Fixed
  [`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md)
  and friends erroring out when no local FreeSurfer installation is
  available: the nilearn ROI atlas fallback is only used at the
  resolution it exists at (`fsaverage5`), and is no longer loaded when
  no ROI outline was requested.

## verywise 1.3.8

- Users can now specify `save_cov` argument to save the vertex-wise
  covariance between two beta estimates. This is useful for plotting and
  probing interactions.
- Added a `<hemi>.<measure>.model.summary.yml` output for quickly
  inspecting results and model details that were previously only
  available in the log.
- Included more flexible cut-off logic to inspect difference maps
- `se` of non-fitted models are now set to NA for consistency with beta
  values.

## verywise 1.3.7

## verywise 1.3.3

## verywise 1.3.2

- Better messaging interface with cli

## verywise 1.3.1

- We’ve got a distributed / federated pipeline folks
