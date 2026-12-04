# Settings for threshold-free cluster enhancement

Collects the TFCE settings into a single validated object, so that the
`run_*` functions take one `tfce_control` argument rather than a handful
of loose ones. This mirrors how `lmm_control` wraps
[`lme4::lmerControl()`](https://rdrr.io/pkg/lme4/man/lmerControl.html).

## Usage

``` r
vw_tfce_control(
  terms = NULL,
  nperm = 1000,
  tail = 2,
  E = 1,
  H = 2,
  n_steps = 100,
  p = 0.05,
  perm_type = c("within_between", "within", "between", "free")
)
```

## Arguments

- terms:

  Character vector naming the model term(s) to correct, as they appear
  in the `stack_names.txt` output file. **Required** when `mtc` includes
  `"tfce"`: unlike the other corrections, TFCE costs a full permutation
  run *per term*, so the choice is explicit rather than implied.

- nperm:

  Number of permutations per term. Default: 1000. The smallest p-value
  obtainable is `1 / (nperm + 1)`, so `nperm` should be comfortably
  larger than `1 / p`.

- tail:

  `2` for a two-sided test (default), `1` or `-1` for one-sided.

- E, H:

  Cluster-extent and height exponents, see
  [`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md).
  Defaults: `E = 1`, `H = 2` (the convention for surface data).

- n_steps:

  Number of threshold steps to integrate over. Default: 100.

- p:

  Family-wise error threshold used to build the output cluster map.
  Default: 0.05.

- perm_type:

  Permutation scheme, used only by the mixed-model pipeline
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md),
  where observations are not freely exchangeable. One of
  `"within_between"` (default), `"within"`, `"between"` or `"free"`, see
  [`vw_perm_blocks()`](https://seredef.github.io/verywise/reference/vw_perm_blocks.md).
  Ignored by
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
  which permutes freely because it has no grouping factor.

## Value

An object of class `vw_tfce_control`: a validated `list` with one
element per argument.

## See also

[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md),
[`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md).

## Author

Serena Defina, 2026.

## Examples

``` r
# Correct a single term with the defaults
vw_tfce_control(terms = "age")
#> <vw_tfce_control>
#> • terms: age
#> • nperm: 1000
#> • tail: 2
#> • E, H: 1, 2
#> • n_steps: 100
#> • p: 0.05
#> • perm: within_between

# A cheaper configuration, e.g. while tuning a model
vw_tfce_control(terms = c("age", "sexMale"), nperm = 200, n_steps = 50)
#> <vw_tfce_control>
#> • terms: age, sexMale
#> • nperm: 200
#> • tail: 2
#> • E, H: 1, 2
#> • n_steps: 50
#> • p: 0.05
#> • perm: within_between
```
