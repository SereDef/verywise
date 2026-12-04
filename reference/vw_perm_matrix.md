# Permutation index matrix

Draws `nperm` independent permutations of `n_obs` observations, and
their inverses (which is what
[`vw_perm_tmaps()`](https://seredef.github.io/verywise/reference/vw_perm_tmaps.md)
actually indexes with).

## Usage

``` r
vw_perm_matrix(n_obs, nperm)
```

## Arguments

- n_obs:

  Number of observations.

- nperm:

  Number of permutations.

## Value

A `list` with the `nperm` x `n_obs` integer matrices `perm` (each row a
permutation) and `inv` (each row its inverse).

## Details

Uses the session RNG, which the `run_*` functions have already seeded
reproducibly via
[`vw_prepare_session()`](https://seredef.github.io/verywise/reference/vw_prepare_session.md).

## Author

Serena Defina, 2026.
