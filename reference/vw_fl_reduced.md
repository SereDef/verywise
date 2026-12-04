# Pre-compute everything a Freedman-Lane permutation run needs

Prepares the reduced ("nuisance only") model for testing one term, plus
the permutation-indexed design vectors that
[`vw_perm_tmaps()`](https://seredef.github.io/verywise/reference/vw_perm_tmaps.md)
multiplies the brain data by.

Nothing here depends on the brain data, so this is computed once per
tested term rather than once per chunk of vertices.

## Usage

``` r
vw_fl_reduced(template, k, perm_inv)
```

## Arguments

- template:

  A `vw_lm_template`, see
  [`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md).

- k:

  Integer index of the design-matrix **column** being tested.

- perm_inv:

  The `inv` matrix from
  [`vw_perm_matrix()`](https://seredef.github.io/verywise/reference/vw_perm_matrix.md).

## Value

A `list` with one element per imputed dataset, each holding the reduced
design `Xr` and projection `Hr`, the permutation-indexed matrices `G`
(for the coefficient) and `Gw` (for the residual norm), the
weight-scaled orthonormal basis `Qsw`, and the scalars needed to turn
those into a t-statistic.

## Details

The tested term is identified by its column in the design matrix, not by
a formula term. These are not interchangeable: a factor with three
levels contributes two design columns, neither of which is a formula
term on its own, so the reduced model is built by dropping a *column* of
\\X\\.

**On weights.** The weights are folded into the fixed design vectors
(`hk`, `Q`, `w` itself) *before* they are re-indexed by the inverse
permutation. This is not interchangeable with whitening the residuals
and then permuting them: \\\sqrt{w}\\ belongs to an observation *row*,
while a permutation moves residuals between rows, so \\D\_{\sqrt w} P
R_0 \neq P D\_{\sqrt w} R_0\\. Getting this the wrong way round leaves
unweighted runs correct and weighted runs quietly wrong.

## See also

[`vw_perm_tmaps()`](https://seredef.github.io/verywise/reference/vw_perm_tmaps.md),
[`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md).

## Author

Serena Defina, 2026.
