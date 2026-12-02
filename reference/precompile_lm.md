# Pre-compute the design matrices (and projections) for a vertex-wise linear model

For a single-level linear model, the design matrix \\X\\ is identical at
every vertex: only the outcome changes. This means that the most
expensive parts of the ordinary least squares (OLS) solution can be
computed **once**, before the vertex-wise loop:

\$\$(X'WX)^{-1} \quad \text{and} \quad H = (X'WX)^{-1}X'W\$\$

Coefficients for any outcome are then obtained with a single matrix
multiplication \\\hat{\beta} = HY\\, where \\Y\\ can hold *many*
vertices at once (one column per vertex). This is the key trick behind
the speed of
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
(inherited from the `QDECR` package) and it makes the linear model about
two orders of magnitude faster than the one-model-per-vertex strategy
used in
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).

## Usage

``` r
precompile_lm(formula, data_list, weights = NULL, verbose = TRUE)
```

## Arguments

- formula:

  A two-sided `formula` object. Only the right-hand side is used here
  (the left-hand side, i.e. the brain measure, is supplied at each
  vertex). Random-effect (`lme4`-style) terms are not allowed.

- data_list:

  A `list` of `data.frame` objects, typically constructed by
  [`imp2list()`](https://seredef.github.io/verywise/reference/imp2list.md).
  Each element must contain all variables referenced by `formula`.

- weights:

  Either `NULL` (ordinary least squares), a numeric vector of
  observation weights with one element per row of each dataset, or a
  character string naming a column in each dataset that holds the
  weights. Weights must be strictly positive.

- verbose:

  Logical. If `TRUE`, emits a `cli` progress step.

## Value

An object of class `vw_lm_template`: a `list` with elements

- `X`:

  List of `m` design matrices (`n_obs` x `n_terms`).

- `H`:

  List of `m` projection matrices \\(X'WX)^{-1}X'W\\ (`n_terms` x
  `n_obs`).

- `XtX_inv`:

  List of `m` unscaled covariance matrices \\(X'WX)^{-1}\\.

- `dXtX`:

  List of `m` numeric vectors: `diag(XtX_inv)`, used for standard
  errors.

- `w`:

  List of `m` weight vectors (or `NULL` entries if unweighted).

- `sw`:

  List of `m` weight sums, and `sum(log(w))` (for the AIC).

- `keep`:

  Integer vector of the rows (observations) used in the model, i.e.
  those with complete data on all model variables.

- `n_obs`:

  Number of observations actually used (`length(keep)`).

- `n_terms`, `df`:

  Number of fixed-effect terms and residual degrees of freedom
  (`n_obs - n_terms`).

- `terms`:

  Character vector of fixed-effect term names.

- `has_intercept`:

  Logical, whether the model includes an intercept (determines how
  \\R^2\\ is computed).

- `m`:

  Number of (imputed) datasets.

## See also

[`chunk_lm()`](https://seredef.github.io/verywise/reference/chunk_lm.md),
which consumes this object, and
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
for the main interface.

## Author

Serena Defina, 2026.
