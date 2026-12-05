# Estimate a single outcome linear mixed model and extract statistics

Fits a linear mixed model to a single vertex outcome using
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and extracts
fixed effects and model fit statistics. This function is called
repeatedly across all cortical vertices during vertex-wise analysis in
the
[`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md)
pipeline.

## Usage

``` r
single_lmm(
  imp,
  y,
  y_name,
  model_formula = NULL,
  REML,
  lmm_control,
  weights = NULL,
  cov_eff = NULL
)
```

## Arguments

- imp:

  A data.frame containing the phenotype dataset (in verywise format).

- y:

  A numeric vector of outcome values representing a single vertex from
  the super-subject matrix.

- y_name:

  String with the outcome name (as specified in the formula)

- model_formula:

  A model formula object. This should specify a linear mixed model
  `lme4` syntax. Example:
  `vw_thickness ~ age * sex + site + (1|participant_id)`.

- REML:

  Logical specifying whether to optimize the REML criterion (as opposed
  to the log-likelihood). Default: TRUE. Use `REML = FALSE` if you
  intend to do model comparison (using AIC output).

- lmm_control:

  Optional list (of correct class, resulting from
  [`lme4::lmerControl()`](https://rdrr.io/pkg/lme4/man/lmerControl.html)
  containing control parameters to be passed to
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) (e.g.
  optimizer choice, convergence criteria, see the `?lmerControl`
  documentation for details. Default: (uses default settings).

- weights:

  Optional string or numeric vector of weights for the linear mixed
  model. You can use this argument to specify inverse-probability
  weights. If this is a string, the function look for a column with that
  name in the phenotype data. Note that these are not normalized or
  standardized in any way. Default: `NULL` (no weights).

- cov_eff:

  A vector or fixed effect term indices for which to extract a
  covariance (used in simple slope analyses).

## Value

The same named `list` as
[`refit_lmm()`](https://seredef.github.io/verywise/reference/refit_lmm.md)
(the two functions share their output formatting step, see
[`extract_lmm_stats()`](https://seredef.github.io/verywise/reference/extract_lmm_stats.md)):
**On error:** a single `error` element with the message produced by
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html). **On
success:** `stats` (a `data.frame` of `term`, `qhat` and `se`, one row
per fixed-effect term), `resid`, `model_fit`, `cov` and `warning`.

## See also

[`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md)
for the main interface.
