# Create the file-backed containers for the model results

One
[bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
per statistic, all with one column per vertex. The names (and order) of
the returned list are the `stat_names` understood by
[`convert_to_mgh()`](https://seredef.github.io/verywise/reference/convert_to_mgh.md).

## Usage

``` r
vw_build_output_fbms(
  result_path,
  n_terms,
  n_verts,
  n_resid,
  n_fit_stats,
  with_cov = FALSE,
  verbose = FALSE
)
```

## Arguments

- result_path:

  Base path of the output files.

- n_terms:

  Number of (fixed effect) model terms.

- n_verts:

  Number of vertices in the template.

- n_resid:

  Number of residuals per vertex (i.e. observations used).

- n_fit_stats:

  Number of model fit statistics stored per vertex.

- with_cov:

  Logical, whether to also create a covariance container.

- verbose:

  Logical.

## Value

A named `list` of
[bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects: `coef`, `se`, `p`, `mfit`, `resid` and (optionally) `cov`.

## Author

Serena Defina, 2026.
