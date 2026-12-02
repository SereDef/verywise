# Flag FBM columns that satisfy a condition

Shared engine of
[`fbm_col_has_0()`](https://seredef.github.io/verywise/reference/fbm_col_has_0.md)
and
[`fbm_col_has_na()`](https://seredef.github.io/verywise/reference/fbm_col_has_na.md):
applies `flag_fun` to each (optionally sub-selected) column of a
file-backed matrix, in memory-safe blocks, and reports how many columns
were flagged.

## Usage

``` r
fbm_flag_cols(
  X,
  flag_fun,
  reason,
  n_cores = 1,
  row.ind = bigstatsr::rows_along(X),
  col.ind = bigstatsr::cols_along(X),
  row.mask = NULL,
  col.mask = NULL,
  verbose = FALSE
)
```

## Arguments

- X:

  The file-backed matrix (FBM) object.

- flag_fun:

  A function taking one column (numeric vector) and returning a single
  logical: `TRUE` means "flag this column".

- reason:

  Character vector describing why columns are flagged, used to build the
  message. The first element completes the sentence "Ignoring N vertices
  (x%) ..."; further elements are printed underneath.

- n_cores:

  Number of cores for parallelization (default = 1).

- row.ind, col.ind:

  Indicators for rows / columns.

- row.mask, col.mask:

  Optional sub-selection of rows / columns.

- verbose:

  Logical (default = `FALSE`).

## Value

A (large) logical vector, `TRUE` where the column was flagged.

## Author

Serena Defina, 2026.
