# Name of the p-value transformation required by a correction strategy

Maps the `mtc` argument of the `run_*` functions to the extra
"statistic" that
[`convert_to_mgh()`](https://seredef.github.io/verywise/reference/convert_to_mgh.md)
should write out: FDR-adjusted p-values for `"fdr"`, or
\\-\log\_{10}(p)\\ maps (the input of FreeSurfer's `mri_surfcluster`)
for `"mcz"`.

## Usage

``` r
vw_pval_transform(mtc)
```

## Arguments

- mtc:

  Multiple testing correction strategy: `"mcz"` or `"fdr"`.

## Value

A character string, one of `"fdr"` or `"-log10p"`.

## Author

Serena Defina, 2026.
