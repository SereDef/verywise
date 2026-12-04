# Names of the p-value transformations required by the correction strategies

Maps the `mtc` argument of the `run_*` functions to the extra
"statistics" that
[`convert_to_mgh()`](https://seredef.github.io/verywise/reference/convert_to_mgh.md)
should write out: FDR-adjusted p-values for `"fdr"`, and
\\-\log\_{10}(p)\\ maps (the input of FreeSurfer's `mri_surfcluster`)
for `"mcz"` and `"rft"`.

Since `mtc` may name several strategies, this returns a (possibly empty)
*vector*, which the callers splice into the `stat_names` of
[`convert_to_mgh()`](https://seredef.github.io/verywise/reference/convert_to_mgh.md).

## Usage

``` r
vw_pval_transform(mtc)
```

## Arguments

- mtc:

  Character vector of correction strategies, see
  [`check_mtc()`](https://seredef.github.io/verywise/reference/check_mtc.md).

## Value

A character vector containing any of `"fdr"` and `"-log10p"`. `"tfce"`
needs no extra transformation here: it builds its own maps from the
permutation null.

## Author

Serena Defina, 2026.
