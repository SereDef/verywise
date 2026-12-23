# Compute vertex-wise differences between two maps

Calculates the difference (`a - b`) between two cortical surface maps,
for each hemisphere, and prints a summary of it: the distribution of the
difference and the number of vertices where `a` is lower or higher than
`b` (by more than each of `cutoffs`).

## Usage

``` r
vw_diff(
  a = NULL,
  b = NULL,
  lh_a = NULL,
  lh_b = NULL,
  rh_a = NULL,
  rh_b = NULL,
  label_a = "a",
  label_b = "b",
  cutoffs = 0,
  digits = 3,
  verbose = TRUE
)
```

## Arguments

- a, b:

  The two maps. Each is a `list(lh = , rh = )` whose elements are
  numeric vectors or paths of `.mgh` files (e.g. one element of
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)),
  or a single vector or path. A single path is assigned to the
  hemisphere its file name starts with; a single vector is treated as
  one hemisphere.

- lh_a, lh_b, rh_a, rh_b:

  Alternatively, the maps one hemisphere at a time (numeric vectors or
  file paths). Not with `a` and `b`.

- label_a, label_b:

  Names of the two maps in the printed summary.

- cutoffs:

  Numeric vector of absolute-difference thresholds to report, in
  addition to the base `a < b` comparison at 0. For each nonzero cutoff
  `c`, prints the count/percentage of vertices where `a` exceeds `b` by
  more than `c`, and where `b` exceeds `a` by more than `c`. `0` is
  always included even if not explicitly passed. Default: `0`.

- digits:

  Integer, number of decimal places for the summary statistics row.
  Default: `3`.

- verbose:

  Logical. Print the summary (default `TRUE`).

## Value

A named list containing `lh` and `rh` numeric vectors representing the
calculated differences (`a - b`), `NULL` for a hemisphere not given.

## See also

[`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)
to draw the difference,
[`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
to compare the fit of two models, and `vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
aic <- get_maps("path/to/results", "aic", model = c("agesqr", "sexint"),
                measure = "area")
vw_diff(aic$agesqr, aic$sexint, label_a = "agesqr", label_b = "sexint",
        cutoffs = c(0, 2))
}
```
