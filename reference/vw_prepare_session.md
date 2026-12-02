# Prepare the R session for a vertex-wise analysis

Silences the `bigstatsr` float downcast warning and sets a parallel-safe
RNG (`"L'Ecuyer-CMRG"`) with the requested seed.

## Usage

``` r
vw_prepare_session(seed)
```

## Arguments

- seed:

  Integer random seed.

## Value

Invisibly, the previous
[`options()`](https://rdrr.io/r/base/options.html) values, so that the
caller can restore them with `on.exit(options(old_opts), add = TRUE)`.

## Author

Serena Defina, 2026.
