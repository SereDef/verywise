# Fit the fast LMM for a whole chunk of vertices

Solves the single-random-intercept model for many vertices at once,
using the quantities pre-computed by
[`precompile_fastlmm()`](https://seredef.github.io/verywise/reference/precompile_fastlmm.md),
and pools the results across imputed datasets with Rubin's rules.

## Usage

``` r
chunk_fastlmm(Y, template, pvalue_method = "t", min_pvalue = 2^-149)
```

## Arguments

- Y:

  Numeric matrix of brain data: one **row per observation** (already
  restricted and ordered to `template$keep`) and one **column per
  vertex**.

- template:

  A `vw_fastlmm_template`, see
  [`precompile_fastlmm()`](https://seredef.github.io/verywise/reference/precompile_fastlmm.md).

- pvalue_method:

  Either `"t"` (default, using the residual degrees of freedom) or
  `"t-as-z"` (normal approximation, as
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
  uses).

- min_pvalue:

  Numeric lower bound for p-values, to avoid \\-\log\_{10}(0) =
  \infty\\. Default: `2^-149`.

## Value

A named `list` of matrices, each with one column per vertex:

- `coef`, `se`, `p`:

  `n_terms` x `n_vertices` pooled estimates.

- `resid`:

  `n_obs` x `n_vertices` conditional residuals.

- `mfit`:

  5 x `n_vertices` fit statistics, see `FASTLMM_FIT_STATS`.

## Details

For every candidate \\\lambda\\ the chunk is solved in closed form (see
the top of this file), the profile (RE)ML log-likelihood is evaluated,
and the maximising \\\lambda\\ is selected **per vertex** with
[`max.col()`](https://rdrr.io/r/base/maxCol.html). Vertices that end up
sharing a \\\lambda\\ are then finished together, so each Cholesky
factor is reused rather than recomputed.

Note that \\\lambda\\ is chosen from the grid, so it is discrete. With
the default grid that is a fine resolution on the variance *ratio*, and
the fixed-effect estimates are far less sensitive to it than the
variance components are.

Residuals are returned **conditional** on the fitted random intercept,
i.e. at the \\\sigma^2\\ level, since that is what the smoothness
estimate (`mris_fwhm`) should see. The random intercept is the best
linear unbiased predictor \\\hat u_k = w_k \sum\_{i \in k} (y_i -
x_i'\hat\beta)\\.

## See also

[`precompile_fastlmm()`](https://seredef.github.io/verywise/reference/precompile_fastlmm.md),
[`vw_pool_fast()`](https://seredef.github.io/verywise/reference/vw_pool_fast.md),
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md).

## Author

Serena Defina, 2026.
