# Coerce a phenotype column into a numeric predictor

Used by
[`validate_pheno()`](https://seredef.github.io/verywise/reference/validate_pheno.md)
to turn the variables named in `roi_associations` into something that
can be multiplied by a coefficient:

- numeric and logical columns are used as they are,

- factors (and character columns) whose *labels* are numbers (e.g.
  `"1"`, `"2.5"`) take those values,

- binary factors / character columns are dummy-coded `0`/`1`, with the
  **first** level as the reference, so the simulated coefficient is the
  difference between the two groups,

- anything else (a categorical variable with more than two levels) is an
  error, because a single coefficient cannot describe it.

## Usage

``` r
as_numeric_predictor(x, var = "")
```

## Arguments

- x:

  A column of the phenotype data.

- var:

  The column name, used in error messages.

## Value

A numeric vector of the same length as `x`.

## Author

Serena Defina, 2026.
