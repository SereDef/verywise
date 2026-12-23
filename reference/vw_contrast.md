# Test the difference between two terms of one model

Tests, at every vertex, whether two coefficients of the same model
differ: the estimate is \\\beta_a - \beta_b\\ and its standard error
\\\sqrt{SE_a^2 + SE_b^2 - 2\\\mathrm{cov}(\beta_a, \beta_b)}\\. For
example, whether the effect of one exposure is larger than that of
another, or whether two levels of a factor differ (when neither is the
reference level).

This needs the covariance between the two estimates, which the pipeline
saves when asked: run
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
or
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
with `save_cov = c("<term a>", "<term b>")`. It is written to
`<hemi>.<measure>.cov.mgh`, and the two terms are recorded in the model
summary.
[`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md),
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
and the multi-site pipelines do not save it.

## Usage

``` r
vw_contrast(
  res_dir,
  model = NULL,
  term,
  measure,
  hemi = c("both", "lh", "rh"),
  fdr = TRUE,
  verbose = TRUE
)
```

## Arguments

- res_dir:

  Path to a results folder: one model's output directory, or a folder
  that contains several of them (in sub-folders).

- model:

  The model, as in
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md).
  Can be left out when `res_dir` holds a single model.

- term:

  The two terms, as in `stack_names.txt`. The estimate is
  `term[1] - term[2]`.

- measure:

  The brain measure (e.g. `"thickness"`, `"area"`), one value.

- hemi:

  `"both"` (default), `"lh"` or `"rh"`.

- fdr:

  Logical. Also return Benjamini-Hochberg q-values (default `TRUE`),
  over the cortex vertices of the template, as the pipelines do.

- verbose:

  Logical. Print a summary (default `TRUE`).

## Value

A list with elements `estimate`, `se`, `t`, `p` and (with `fdr = TRUE`)
`q`, each a `list(lh = , rh = )` of vectors (`NULL` for a hemisphere not
asked for). Write them to `.mgh` files with
[`write_mgh()`](https://seredef.github.io/verywise/reference/write_mgh.md)
to plot them, or pass them to
[`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md).

## Details

The p-values use the t distribution with the degrees of freedom the run
recorded (`residual_df`: with weights in
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md),
the number of participants minus one), and the normal distribution when
there are none (runs made with `pvalue_method = "t-as-z"`, or summaries
from before 1.4.0). With multiple imputation, the covariance is pooled
with Rubin's rules like the standard errors, and the degrees of freedom
are those of the complete data.

The result is corrected for multiple testing by FDR only. To run a
cluster-wise correction on it, or for a contrast of more than two terms,
reparameterise the model so that the contrast is a term of its own (e.g.
recode the factor so that one of the two levels is the reference).

This compares two terms of **one fit**. It is not a test of the same
term in two models, or in two samples: see
`vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
con <- vw_contrast("path/to/results", model = "agesqr",
                   term = c("age", "age2"), measure = "area")
plot_vw_surf(lh = con$t$lh, rh = con$t$rh)
}
```
