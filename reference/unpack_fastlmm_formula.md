# Split a mixed-model formula into its fixed part and grouping factor

Validates that `formula` specifies **exactly one random intercept** and
nothing more, then returns the fixed-effect formula and the name of the
grouping variable.

## Usage

``` r
unpack_fastlmm_formula(formula)
```

## Arguments

- formula:

  A model formula, e.g. `vw_thickness ~ age + sex + (1 | id)`.

## Value

A `list` with the fixed-effect `formula` and the `group` variable name.

## Details

The closed form in this file is only valid for a single random intercept
with homoscedastic residuals, because that is what makes the marginal
covariance block-diagonal with the compound-symmetric blocks exploited
above. Random slopes, nested and crossed terms all break that structure.

[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
accepts arbitrary `lme4` formulas, so this cannot be left implicit:
anything richer is rejected here with a pointer to that function, rather
than silently fitted as something it is not.

## Author

Serena Defina, 2026.
