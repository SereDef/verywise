# Settings for the variance-ratio search

Groups the three knobs that control how the variance ratio \\\lambda =
\tau^2/\sigma^2\\ is estimated at each vertex. Pass the result to the
`lambda_search` argument of
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
or
[`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md).

The defaults are sensible for essentially any dataset, so this exists
for the rare case where they are not: an unusual variance structure, or
a run where you want the old grid-only behaviour back.

## Usage

``` r
lambda_search_control(
  grid = c(0, 10^seq(-6, 2, length.out = 40)),
  n_refine = 8L,
  n_refine_rounds = 2L
)
```

## Arguments

- grid:

  Numeric vector of candidate \\\lambda\\ values for the coarse pass.
  Must be finite and non-negative; it is sorted and de-duplicated. The
  default is exactly zero plus 40 log-spaced values from \\10^{-6}\\ to
  \\10^{2}\\, i.e. an ICC from 0 to 0.99. (`NULL` also selects it.)

- n_refine:

  Integer. How many new \\\lambda\\ values to evaluate *inside* the
  winning bracket, per round. `0` disables refinement entirely, leaving
  the estimate on `grid`. Default: 8.

- n_refine_rounds:

  Integer. How many times to re-bracket and refine again. `0` also
  disables refinement. Default: 2.

## Value

An object of class `lambda_search_control`: a `list` with `grid`,
`n_refine` and `n_refine_rounds`.

## Details

The search runs in two stages. First every \\\lambda\\ in `grid` is
evaluated at every vertex, which locates the right basin. Each vertex's
winner then sits in a bracket between its two grid neighbours, and the
refinement narrows that bracket.

**The two refinement arguments are different axes, not two ways of
saying the same thing:**

- `n_refine` is the *width* of a round. Putting `n_refine` interior
  points in a bracket splits it into `n_refine + 1` pieces. The next
  bracket runs from the candidate below the round's winner to the
  candidate above it, i.e. two of those pieces, unless the previous
  winner is still the best (with an even `n_refine` it sits between two
  of the new points, giving a one-piece bracket). So one round shrinks
  the bracket by a factor between `(n_refine + 1) / 2` and
  `n_refine + 1`.

- `n_refine_rounds` is the *depth*: how many times that narrowing
  repeats.

Precision is therefore multiplicative in the rounds, while the cost
grows only additively. That is why both are exposed: several rounds buy
resolution more cheaply than one very wide round. But each round gives
up up to a factor 2 (the two-piece bracket), so very narrow rounds
(`n_refine = 2`) are not the cheapest either.

In the table, *bracket shrinkage* is the final bracket width relative to
the starting one (two steps of the default grid), as the median and
range over optima placed at random; *error* is the median and largest
relative error of \\\hat\lambda\\ against the exact optimum (simulated
with the same bracketing rules). *Factorizations* counts the
\\A(\lambda)\\ factorizations that dominate the work, measured on a
40-group, 200-vertex problem (the count grows with every round because
each bracket splits, so it depends on the data):

|  |  |  |  |  |
|----|----|----|----|----|
| `n_refine` | `n_refine_rounds` | bracket shrinkage | error of \\\hat\lambda\\ | factorizations |
| 8 | 1 | 4.5x (4.5-9x) | 2.3% (max 5.4%) | 85 |
| 8 | 2 | 27x (20-81x) | 0.45% (max 1.2%) | 294 |
| 80 | 1 | 40x (40-81x) | 0.29% (max 0.58%) | 361 |
| 2 | 6 | 81x (27-729x) | 0.12% (max 0.88%) | 487 |
| 728 | 1 | 364x (364-729x) | 0.03% (max 0.06%) | 2399 |

The default (`n_refine = 8`, `n_refine_rounds = 2`) is the second row.
One more round (`n_refine_rounds = 3`) brings the median error to about
0.08% (max 0.26%).

**When to change the defaults.**

- `n_refine_rounds = 0` (or `n_refine = 0`) selects \\\lambda\\ from
  `grid` alone. Faster, and the behaviour of
  [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  before version 1.3.10, but it leaves a discretisation error of several
  percent on the variance components. Use it to reproduce an older run,
  or when you genuinely only need \\\hat\beta\\ (the fixed effects are
  far less sensitive to \\\lambda\\ than \\\hat\tau^2\\ is).

- Raising them rarely matters. \\\hat\lambda\\ has a sampling standard
  error of roughly \\\sqrt{2/K}\\ with \\K\\ groups: about 4.5% with
  1000 participants. The default search error (median 0.45%, at most
  1.2%) is well inside that, and the fixed effects are much less
  sensitive to \\\lambda\\ still. In very large samples, if you
  interpret the variance components (\\\hat\tau^2\\, ICC) vertex by
  vertex, `n_refine_rounds = 3` keeps the search error an order of
  magnitude below the sampling error.

- `grid` is worth widening if `run_vw_*` reports \\\hat\lambda\\ piling
  up at its first or last value, which means the optimum lies outside
  the grid and no amount of refinement will find it. The default spans
  \\\lambda \in \[10^{-6}, 10^2\]\\, i.e. an ICC from essentially 0 to
  0.99.

## See also

[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md),
[`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md).

## Author

Serena Defina, 2026.

## Examples

``` r
lambda_search_control()
#> <lambda_search_control>
#> • grid: 41 values in [0, 100]
#> • n_refine: 8
#> • n_refine_rounds: 2
#> ℹ Narrows the grid bracket by about 81x.

# Grid only, no refinement
lambda_search_control(n_refine_rounds = 0)
#> <lambda_search_control>
#> • grid: 41 values in [0, 100]
#> • n_refine: 8
#> • n_refine_rounds: 0
#> ℹ No refinement: lambda is taken from the grid.
```
