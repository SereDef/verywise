# Fit a model, capturing errors, warnings and messages

Thin wrapper used by
[`refit_lmm()`](https://seredef.github.io/verywise/reference/refit_lmm.md)
and
[`single_lmm()`](https://seredef.github.io/verywise/reference/single_lmm.md),
which are called inside parallel loops (over vertices) where conditions
must be *returned* rather than signalled.

## Usage

``` r
fit_quietly(expr)
```

## Arguments

- expr:

  An expression that fits a model. It is evaluated lazily, inside the
  error handler.

## Value

A `list` with elements `fit` (the fitted model, or `NULL` if it failed),
`error` (`NULL` or the error message) and `warning` (a possibly
zero-length character vector of warning / message strings).

## Author

Serena Defina, 2026.
