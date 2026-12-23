# Settings for threshold-free cluster enhancement

Collects the TFCE settings into a single validated object, so that the
`run_*` functions take one `tfce_control` argument rather than a handful
of loose ones. This mirrors how `lmm_control` wraps
[`lme4::lmerControl()`](https://rdrr.io/pkg/lme4/man/lmerControl.html).

## Usage

``` r
tfce_control(
  terms = NULL,
  nperm = 1000,
  tail = 2,
  E = 1,
  H = 2,
  n_steps = 100,
  p = 0.025,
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

  Family-wise error threshold used to build the output cluster map
  (`.tfce.sig.ocn.mgh`). Default: 0.025, i.e. 0.05 Bonferroni-corrected
  for the two hemispheres, which are analysed in separate runs (the same
  convention as `cwp_thr` and FreeSurfer's `--2spaces`). Use 0.05 when
  only one hemisphere is analysed. The corrected p-value maps
  (`.tfce.p.mgh`, `.maxt.p.mgh`) do not depend on `p`: they are
  family-wise error p-values *within* the hemisphere. Without this
  correction, the family-wise error rate over both hemispheres would be
  up to \\1 - 0.95^2 \approx 0.0975\\.

- perm_type:

  Permutation scheme, used only by the mixed-model pipeline
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md),
  where observations are not freely exchangeable. One of
  `"within_between"` (default: shuffle observations within each group,
  then swap whole groups of equal size), `"within"` (only within
  groups), `"between"` (only whole groups of equal size) or `"free"`
  (unrestricted, for comparison only). Ignored by
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
  which permutes freely because it has no grouping factor.

## Value

An object of class `tfce_control`: a validated `list` with one element
per argument.

## See also

[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md),
[`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md).

## Author

Serena Defina, 2026.

## Examples

``` r
# Correct a single term with the defaults
tfce_control(terms = "age")
#> <tfce_control>
#> • terms: age
#> • nperm: 1000
#> • tail: 2
#> • E, H: 1, 2
#> • n_steps: 100
#> • p: 0.025
#> • perm: within_between

# A cheaper configuration, e.g. while tuning a model
tfce_control(terms = c("age", "sexMale"), nperm = 200, n_steps = 50)
#> <tfce_control>
#> • terms: age, sexMale
#> • nperm: 200
#> • tail: 2
#> • E, H: 1, 2
#> • n_steps: 50
#> • p: 0.025
#> • perm: within_between
```
