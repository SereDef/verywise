# Validate the variance-ratio search settings

Accepts either a
[`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
object or a plain named `list` holding any subset of its arguments, so
both of these work:

    lambda_search = vw_lambda_search(n_refine_rounds = 0)
    lambda_search = list(n_refine_rounds = 0)

A partial list is completed with the defaults. `NULL` gives the
defaults.

## Usage

``` r
check_lambda_search(lambda_search)
```

## Arguments

- lambda_search:

  A `vw_lambda_search` object, a named `list`, or `NULL`.

## Value

A validated `vw_lambda_search` object.

## Author

Serena Defina, 2026.
