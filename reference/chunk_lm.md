# Fit linear models for a whole chunk of vertices at once

Solves the (weighted) least squares problem for many vertices
simultaneously, using the quantities pre-computed by
[`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md),
and pools the results across (imputed) datasets with Rubin's rules.

Because every vertex shares the same design matrix, all vertices in a
chunk are fitted with a handful of matrix products rather than one model
fit per vertex. This is the `verywise` implementation of the approach
used by `QDECR::qdecr_fastlm`.

## Usage

``` r
chunk_lm(Y, template, cov_eff = NULL, pvalue_method = "t", min_pvalue = 2^-149)
```

## Arguments

- Y:

  Numeric matrix of outcomes, with one **row per observation** and one
  **column per vertex** (i.e. `template$n_obs` x `n_vertices_in_chunk`).
  Rows must already be restricted (and ordered) to `template$keep`.

- template:

  A `vw_lm_template` object, see
  [`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md).

- cov_eff:

  Optional integer vector of length two giving the indices of the two
  fixed-effect terms whose covariance should be extracted (used in
  simple slope analyses).

- pvalue_method:

  Either `"t"` (p-values from the t-distribution, using the exact
  residual degrees of freedom and, with multiple imputation, the
  Barnard-Rubin adjustment) or `"t-as-z"` (normal approximation, as used
  in
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)).

- min_pvalue:

  Numeric lower bound for p-values, to avoid \\-\log\_{10}(0) =
  \infty\\. Default: `2^-149`.

## Value

A named `list` with one element per statistic. All matrices have one
column per vertex in the chunk:

- `coef`, `se`, `p`:

  `n_terms` x `n_vertices` pooled estimates, standard errors and
  p-values.

- `resid`:

  `n_obs` x `n_vertices` residuals (averaged across imputed datasets).

- `mfit`:

  4 x `n_vertices` fit statistics: \\R^2\\, adjusted \\R^2\\, residual
  standard deviation and AIC (averaged across imputed datasets).

- `cov`:

  1 x `n_vertices` pooled covariance between the two terms in `cov_eff`,
  or `NULL`.

## See also

[`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md),
[`vw_pool_fast()`](https://seredef.github.io/verywise/reference/vw_pool_fast.md),
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md).

## Author

Serena Defina, 2026.
