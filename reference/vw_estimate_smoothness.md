# Estimate the smoothness of the model residuals

Wrapper around
[`estimate_fwhm()`](https://seredef.github.io/verywise/reference/estimate_fwhm.md)
that clamps the estimate to the \[1, 30\] range supported by the
FreeSurfer Monte Carlo simulation tables, and reports what happened.

## Usage

``` r
vw_estimate_smoothness(result_path, hemi, mask, fs_template, verbose = TRUE)
```

## Arguments

- result_path:

  Base path of the output files (where the residuals are).

- hemi:

  Hemisphere.

- mask:

  Vertices to include in the estimation.

- fs_template:

  FreeSurfer template.

- verbose:

  Logical.

## Value

The (clamped) FWHM estimate.

## Author

Serena Defina, 2026.
