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
vw_lambda_search(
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

An object of class `vw_lambda_search`: a `list` with `grid`, `n_refine`
and `n_refine_rounds`.

## Details

The search runs in two stages. First every \\\lambda\\ in `grid` is
evaluated at every vertex, which locates the right basin. Each vertex's
winner then sits in a bracket between its two grid neighbours, and the
refinement narrows that bracket.

**The two refinement arguments are different axes, not two ways of
saying the same thing:**

- `n_refine` is the *width* of a round. Putting `n_refine` interior
  points in a bracket splits it into `n_refine + 1` pieces, so one round
  shrinks the bracket by that factor.

- `n_refine_rounds` is the *depth*: how many times that narrowing
  repeats.

Precision is therefore multiplicative in the rounds —
\\(\texttt{n\\refine}+1)^{\texttt{n\\refine\\rounds}}\\ — while the cost
grows only additively. That is the whole reason both are exposed: buying
resolution in several narrow rounds is much cheaper than buying it all
in one wide one. Measured on a 40-group, 200-vertex problem, counting
the \\A(\lambda)\\ factorizations that dominate the work:

|            |                   |                   |                |
|------------|-------------------|-------------------|----------------|
| `n_refine` | `n_refine_rounds` | bracket shrinkage | factorizations |
| 8          | 1                 | 9x                | 85             |
| 8          | 2                 | 81x               | 294            |
| 80         | 1                 | 81x               | 361            |
| 2          | 6                 | 729x              | 487            |
| 728        | 1                 | 729x              | 2399           |

**When to change the defaults.**

- `n_refine_rounds = 0` (or `n_refine = 0`) selects \\\lambda\\ from
  `grid` alone. Faster, and the behaviour of
  [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  before version 1.3.10, but it leaves a discretisation error of several
  percent on the variance components. Use it to reproduce an older run,
  or when you genuinely only need \\\hat\beta\\ (the fixed effects are
  far less sensitive to \\\lambda\\ than \\\hat\tau^2\\ is).

- There is little point raising them. \\\hat\lambda\\ has a sampling
  standard error of order \\\sqrt{2/K}\\ with \\K\\ groups — tens of
  percent for a typical study — and the default 81-fold narrowing is
  already orders of magnitude inside that. Refining further resolves
  noise.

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
vw_lambda_search()
#> <vw_lambda_search>
#> • grid: 41 values in [0, 100]
#> • n_refine: 8
#> • n_refine_rounds: 2
#> ℹ Narrows the grid bracket by about 81x.

# Grid only, no refinement
vw_lambda_search(n_refine_rounds = 0)
#> <vw_lambda_search>
#> • grid: 41 values in [0, 100]
#> • n_refine: 8
#> • n_refine_rounds: 0
#> ℹ No refinement: lambda is taken from the grid.
```
