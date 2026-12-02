# Vectorized pooling of linear model estimates across imputed datasets

Applies Rubin's rules to estimates and standard errors for many outcomes
(i.e. vertices) at once. This is the matrix equivalent of
[`vw_pool()`](https://seredef.github.io/verywise/reference/vw_pool.md),
which operates one vertex at a time.

## Usage

``` r
vw_pool_fast(
  qhat,
  se,
  m = length(qhat),
  df_com = Inf,
  pvalue_method = "t",
  min_pvalue = 2^-149
)
```

## Arguments

- qhat:

  A `list` of `m` matrices of point estimates (`n_terms` x
  `n_vertices`).

- se:

  A `list` of `m` matrices of standard errors, same dimensions as
  `qhat`.

- m:

  Integer, the number of (imputed) datasets.

- df_com:

  Residual degrees of freedom of the complete-data model. Used for the
  Barnard-Rubin degrees of freedom adjustment (see
  [`barnard.rubin()`](https://seredef.github.io/verywise/reference/barnard.rubin.md)).
  Default: `Inf`.

- pvalue_method:

  Either `"t"` (default) or `"t-as-z"`, see
  [`chunk_lm()`](https://seredef.github.io/verywise/reference/chunk_lm.md).

- min_pvalue:

  Numeric lower bound for p-values. Default: `2^-149`.

## Value

A `list` with the pooled `coef`, `se`, `t` and `p` matrices (and the
degrees of freedom `df` used for the p-values).

## References

Rubin, D.B. (1987). *Multiple Imputation for Nonresponse in Surveys*.
New York: John Wiley and Sons.

Barnard, J. and Rubin, D.B. (1999). Small sample degrees of freedom with
multiple imputation. *Biometrika*, 86, 948-955.

## Author

Serena Defina, 2026.
