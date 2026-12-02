# Print a summary of the (single-level) linear model fit

Companion of `vw_summarize_model_fit()` for
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
whose `mfit` matrix holds the statistics listed in `LM_FIT_STATS`.

## Usage

``` r
vw_summarize_lm_fit(fitstats, verbose = TRUE)
```

## Arguments

- fitstats:

  An
  [bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
  (or matrix) with one row per fit statistic, see `LM_FIT_STATS`.

- verbose:

  Logical (default `TRUE`).

## Value

Invisibly, a named list with the median and range of each statistic.
