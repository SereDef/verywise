# Permuted t-statistic maps for a chunk of vertices

Returns the t-statistic of the tested term under every permutation, for
a whole chunk of vertices at once, without ever refitting a model.

## Usage

``` r
vw_perm_tmaps(Y, prep, m = length(prep), perm_block = 250L)
```

## Arguments

- Y:

  Numeric matrix of brain data: one **row per observation** (already
  restricted and ordered to `template$keep`) and one **column per
  vertex**.

- prep:

  The output of
  [`vw_fl_reduced()`](https://seredef.github.io/verywise/reference/vw_fl_reduced.md).

- m:

  Number of (imputed) datasets.

- perm_block:

  Number of permutations handled per matrix product. Trades memory for
  speed, see Details. Default: 250.

## Value

A numeric matrix of t-statistics with one row per permutation and one
column per vertex in the chunk.

## Details

**Why this is fast.** Freedman-Lane builds the permuted data as
\\Y^\*\_\pi = F_0 + P\_\pi R_0\\, where \\F_0\\ and \\R_0\\ are the
fitted values and residuals of the reduced model. Refitting the full
model then gives, for the tested column \\k\\,

\$\$\hat\beta\_{k,\pi} = h_k^\top (F_0 + P\_\pi R_0) = h_k^\top P\_\pi
R_0\$\$

because \\H X = I\\ makes \\h_k\\ orthogonal to every column of the
reduced design, so \\h_k^\top F_0 = 0\\. Re-indexing \\h_k\\ by the
inverse permutation turns *all* permuted coefficients into a single
matrix product. The residual sums of squares follow the same way, using
\\\lVert (I - QQ^\top) v \rVert^2 = \lVert v \rVert^2 - \lVert Q^\top v
\rVert^2\\.

So each chunk of vertices costs a couple of matrix products rather than
`nperm` model fits, and the brain data is read once.

**`perm_block`.** The residual-norm term needs an `nperm * p` x `n_obs`
matrix, which can get large. Permutations are therefore processed in
blocks, bounding that at `perm_block * p` x `n_obs` while keeping the
products big enough for BLAS to be worth it.

Results are pooled across imputed datasets with Rubin's rules, exactly
as the unpermuted fit is (see
[`vw_pool_fast()`](https://seredef.github.io/verywise/reference/vw_pool_fast.md)).

## References

Freedman, D. and Lane, D. (1983). A nonstochastic interpretation of
reported significance levels. *Journal of Business and Economic
Statistics*, 1, 292-298.

Winkler, A.M., Ridgway, G.R., Webster, M.A., Smith, S.M. and Nichols,
T.E. (2014). Permutation inference for the general linear model.
*NeuroImage*, 92, 381-397.

## See also

[`vw_fl_reduced()`](https://seredef.github.io/verywise/reference/vw_fl_reduced.md),
[`vw_tfce_correct()`](https://seredef.github.io/verywise/reference/vw_tfce_correct.md).

## Author

Serena Defina, 2026.
