# Pre-compute the design and the lambda profile of a vertex-wise fast LMM

Everything that does not depend on the brain data: the design matrix,
the group sums, and, for each candidate variance ratio \\\lambda\\, the
Cholesky factor of \\A(\lambda)\\ and the log-determinants needed by the
profile likelihood.

## Usage

``` r
precompile_fastlmm(
  formula,
  data_list,
  REML = TRUE,
  lambda_search = NULL,
  ridge = 0,
  chol_tol = 1e-12,
  verbose = TRUE
)
```

## Arguments

- formula:

  A model formula with exactly one random intercept, see
  [`unpack_fastlmm_formula()`](https://seredef.github.io/verywise/reference/unpack_fastlmm_formula.md).

- data_list:

  A `list` of `data.frame`s, see
  [`imp2list()`](https://seredef.github.io/verywise/reference/imp2list.md).

- REML:

  Logical. Optimize the restricted likelihood (`TRUE`, default) or the
  likelihood.

- lambda_search:

  Settings for the variance-ratio search: a
  [`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
  object, a named `list` of its arguments, or `NULL` for the defaults.

- ridge:

  Numeric ridge penalty added to the diagonal of \\A(\lambda)\\, for
  numerical stability. Default: 0.

- chol_tol:

  Numeric. Smallest acceptable Cholesky pivot, see
  [`vw_chol()`](https://seredef.github.io/verywise/reference/vw_chol.md).

- verbose:

  Logical.

## Value

An object of class `vw_fastlmm_template`: a `list` with one entry per
imputed dataset (`fits`) plus the shared `terms`, `group`, `keep`,
`n_obs`, `n_groups`, `n_terms`, `df`, `REML` and `m`.

## Details

`ridge` and `chol_tol` are deliberately *not* part of `lambda_search`:
they govern the Cholesky factorization of \\A(\lambda)\\ at a *given*
\\\lambda\\, which also happens on paths where nothing is being searched
for (the final refit at the chosen \\\lambda\\, and the permutation
refits behind `mtc = "tfce"`). They are properties of the design
matrix's conditioning, not of the search strategy.

## See also

[`chunk_fastlmm()`](https://seredef.github.io/verywise/reference/chunk_fastlmm.md),
which consumes this, and
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md).

## Author

Serena Defina, 2026.
