# Describe the observation weights used in a model fit

Builds a short, human-readable description of the observation weights,
for the console log and the `.model.summary.yml` output. Without this, a
weighted run is indistinguishable from an unweighted one in the saved
results.

## Usage

``` r
vw_describe_weights(weights, w = NULL)
```

## Arguments

- weights:

  The `weights` argument as supplied by the user: `NULL`, a single
  character string naming a column in the phenotype data, or a numeric
  vector of one weight per observation.

- w:

  Optional numeric vector of the weights actually used in the fit, i.e.
  after incomplete observations have been dropped. When supplied, the
  description also reports their sum and range.

## Value

A single character string. `"none"` when `weights` is `NULL`, otherwise
the source of the weights, followed by their effective sum and range
when `w` is given.
