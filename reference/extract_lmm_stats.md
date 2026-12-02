# Extract fixed effects and fit statistics from a fitted `lmerMod`

Shared "output formatting" step of
[`refit_lmm()`](https://seredef.github.io/verywise/reference/refit_lmm.md)
and
[`single_lmm()`](https://seredef.github.io/verywise/reference/single_lmm.md):
it extracts the fixed-effect estimates and their standard errors, the
(optional) covariance between two terms, the model residuals and the
model performance metrics described in
[`refit_lmm()`](https://seredef.github.io/verywise/reference/refit_lmm.md).

## Usage

``` r
extract_lmm_stats(fit, cov_eff = NULL, warning_msg = character(0))
```

## Arguments

- fit:

  A fitted [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)
  model.

- cov_eff:

  Optional vector of two fixed-effect term indices for which to extract
  a covariance (used in simple slope analyses).

- warning_msg:

  Character vector of warnings captured while fitting (see
  [`fit_quietly()`](https://seredef.github.io/verywise/reference/fit_quietly.md)).
  Singular-fit boundary warnings are removed from it when singularity is
  already flagged in `model_fit`.

## Value

The success-shaped `list` documented in
[`refit_lmm()`](https://seredef.github.io/verywise/reference/refit_lmm.md).

## Author

Serena Defina, 2026.
