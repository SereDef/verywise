# Compare the fit of two models, vertex by vertex

Finds a model fit map (by default the AIC) of two models with
[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
takes their difference with
[`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)
and reports, per hemisphere, how large it is and in how many vertices
each model fits better.

## Usage

``` r
compare_fit(
  res_dir,
  model,
  measure,
  map = "aic",
  hemi = c("both", "lh", "rh"),
  cutoffs = NULL,
  verbose = TRUE
)
```

## Arguments

- res_dir:

  Path to a results folder: one model's output directory, or a folder
  that contains several of them (in sub-folders).

- model:

  The two models to compare, as in
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md).
  The difference is `model[1] - model[2]`.

- measure:

  The brain measure (e.g. `"thickness"`, `"area"`), one value.

- map:

  The fit map: `"aic"` (default), or any other fit map the two models
  share, e.g. `"r2m"` or `"r2c"`.

- hemi:

  `"both"` (default), `"lh"` or `"rh"`.

- cutoffs:

  Differences to count vertices beyond (see
  [`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)).
  By default `c(0, 2)` for the AIC (lower is better, and a difference of
  more than 2 is the usual rule of thumb for one that matters), `0`
  otherwise.

- verbose:

  Logical. Print the summary (default `TRUE`).

## Value

Invisibly, a `data.frame` with one row per hemisphere (`lh`, `rh`, and
`both` when there are two) and cutoff: the number of vertices compared,
the median and quartiles of the difference, and the percentage of
vertices where `model[1]` is lower than `model[2]` by more than the
cutoff (`pct_a_lower`) and higher by more than it (`pct_a_higher`).

## Details

Comparing AIC values only makes sense for models fitted to the same
observations of the same measure, with the same likelihood. In
particular, the mixed models fit by REML by default (`REML = TRUE`), and
REML AICs cannot compare models with different fixed effects: refit both
with `REML = FALSE` for that. `compare_fit()` warns when the summary
files show either problem.

## See also

`vignette("10-model-fit-comparison")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
compare_fit("path/to/results", model = c("agesqr", "sexint"),
            measure = "area")
}
```
