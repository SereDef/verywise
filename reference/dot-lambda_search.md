# Search for the best variance ratio, per vertex

Finds the \\\lambda\\ that maximizes the profile (RE)ML likelihood at
every vertex: first over a coarse grid, then by narrowing the bracket
around each winner.

This is shared by
[`chunk_fastlmm()`](https://seredef.github.io/verywise/reference/chunk_fastlmm.md)
(participants as groups) and
[`chunk_dlmm()`](https://seredef.github.io/verywise/reference/chunk_dlmm.md)
(study sites as groups): the two differ only in how they assemble the
sufficient statistics, not in how \\\lambda\\ is found.

## Usage

``` r
.lambda_search(
  XtY,
  S,
  YtY,
  lambda_prof,
  XtX,
  G,
  n_per_group,
  REML = TRUE,
  df,
  n_refine = 8L,
  n_refine_rounds = 2L,
  ridge = 0,
  chol_tol = 1e-12
)
```

## Arguments

- XtY:

  The \\p \times V\\ cross-product of design and outcome.

- S:

  The \\K \times V\\ group sums of the outcome.

- YtY:

  Length-\\V\\ vector of outcome sums of squares.

- lambda_prof:

  Pre-computed profiles for the coarse grid, see
  `.fastlmm_lambda_profile()`.

- XtX, G, n_per_group:

  The design cross-product, group sums and group sizes, needed to build
  profiles at new \\\lambda\\ values.

- REML, df:

  See
  [`precompile_fastlmm()`](https://seredef.github.io/verywise/reference/precompile_fastlmm.md).

- n_refine, n_refine_rounds:

  Refinement settings, see
  [`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md).

- ridge, chol_tol:

  See
  [`precompile_fastlmm()`](https://seredef.github.io/verywise/reference/precompile_fastlmm.md).

## Value

A `list` with, per vertex, the chosen `lambda`, the `beta` estimates,
the residual sum of squares `Q` in the \\V\\ metric, and the attained
`logLL`.

## Details

The grid only has to find the right basin; the refinement pins down the
optimum. Each round brackets every vertex's current best \\\lambda\\
between its two neighbouring candidates and evaluates `n_refine` points
inside.

There are two costs, and they scale differently. Vertices sharing a
bracket are evaluated together, and those sets partition the chunk, so
the *per-vertex* work is about `n_refine` full-chunk evaluations per
round whatever the number of brackets. The \\A(\lambda)\\ factorizations
are not: each candidate \\\lambda\\ needs its own, once per bracket, so
a round costs `n_refine` times the number of distinct \\\lambda\\ values
currently in play — and that number grows with every round, since each
bracket splits. This is why `n_refine_rounds` is cheap but not free, and
why the two knobs are separate (see
[`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)).

Without any refinement the estimate is only as good as the grid, which
shows up as a several-percent error on the variance components. There is
no point resolving \\\lambda\\ far below its own sampling uncertainty
though: with \\K\\ groups that is of order \\\sqrt{2/K}\\, i.e. tens of
percent, so two rounds is already orders of magnitude inside it.

## Author

Serena Defina, 2026.
