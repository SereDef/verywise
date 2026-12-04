# Clamp a smoothness estimate to the usable range

Restricts a FWHM estimate to \[1, 30\] mm, reporting when it had to.

Both cluster-wise correction methods need this. `"mcz"` can only look up
the Monte Carlo tables FreeSurfer ships, which exist for `fwhm01` to
`fwhm30`, so an out-of-range value silently finds no table at all.
`"rft"` takes the smoothness as a continuous value, but a degenerate one
(say 0.5 mm, below the average vertex spacing) makes the random field
approximation meaningless.

## Usage

``` r
vw_clamp_fwhm(fwhm, verbose = TRUE)
```

## Arguments

- fwhm:

  Numeric smoothness estimate, in mm.

- verbose:

  Logical. Whether to report a clamped value.

## Value

The clamped FWHM.

## Author

Serena Defina, 2026.
