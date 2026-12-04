# Draw restricted permutations respecting exchangeability blocks

Generates permutations that preserve the dependence induced by a
grouping factor (e.g. repeated measures of the same participant).

## Usage

``` r
vw_perm_blocks(
  group,
  nperm,
  type = c("within_between", "within", "between", "free")
)
```

## Arguments

- group:

  Integer vector of group indices, one per observation, with values in
  `1:n_groups`.

- nperm:

  Number of permutations to draw.

- type:

  Permutation scheme:

  - `"within_between"` (default) - shuffle observations within each
    group, then swap whole groups of equal size.

  - `"within"` - only shuffle within groups.

  - `"between"` - only swap whole groups of equal size, keeping the
    order inside each group.

  - `"free"` - unrestricted. Only valid when there is no clustering to
    respect, and provided mainly for comparison.

## Value

A `list` with the `nperm` x `n_obs` integer matrices `perm` (each row a
permutation of `1:n_obs`) and `inv` (each row its inverse).

## Details

Groups are addressed by the contiguous integer index that
[`precompile_fastlmm()`](https://seredef.github.io/verywise/reference/precompile_fastlmm.md)
builds, never by label or by position in a
[`table()`](https://rdrr.io/r/base/table.html). That matters:
identifiers in this package are arbitrary strings (`folder_id`,
participant IDs), and indexing by table position silently mismatches
groups unless the labels happen to be `1:K` in order.

Groups whose size is unique cannot be swapped with anything, so under
`"between"` they stay in place; under `"within_between"` their own
observations are still shuffled.

## References

Winkler, A.M., Ridgway, G.R., Webster, M.A., Smith, S.M. and Nichols,
T.E. (2014). Permutation inference for the general linear model.
*NeuroImage*, 92, 381-397.

## Author

Serena Defina, 2026.
