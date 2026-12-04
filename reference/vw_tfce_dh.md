# Integration step for threshold-free cluster enhancement

Picks the threshold step `dh` that
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md)
integrates over, from the observed statistic map.

## Usage

``` r
vw_tfce_dh(stat, n_steps = 100)
```

## Arguments

- stat:

  Numeric vector of vertex-wise statistics (the *observed* map).

- n_steps:

  Number of integration steps. Default: 100.

## Value

A single positive number.

## Details

`dh` must be the **same** for the observed map and every permuted map,
which is why it is computed once, here, rather than inside
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md).
A step size derived separately from each map would make every
permutation integrate a different grid, so the resulting maximum
statistics would not be exchangeable and the permutation p-values would
be subtly wrong.

## See also

[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md),
which requires `dh`.

## Author

Serena Defina, 2026.

## Examples

``` r
# The largest |t| is 4, so 100 steps of 0.04 reach it exactly
vw_tfce_dh(c(-4, 1, 2))
#> [1] 0.04
```
