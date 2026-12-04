# Summarize the variance-ratio search settings for the model summary

Flattens a
[`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
object into the few scalars worth recording in
`<hemi>.<measure>.model.summary.yml`. The grid itself is described
rather than written out, since it can hold hundreds of values.

## Usage

``` r
.lambda_search_summary(lambda_search)
```

## Arguments

- lambda_search:

  A `vw_lambda_search` object.

## Value

A named `list`.

## Author

Serena Defina, 2026.
