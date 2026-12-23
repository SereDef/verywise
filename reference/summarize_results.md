# Overview of the results in a folder

Prints, for each model in a results folder, what was fitted and what
came out of it: the formula and the pipeline that ran it, the number of
observations and vertices, the corrections applied, the clusters each
correction found per term (with the share of the surface they cover),
and the model fit. Everything is read from the `.model.summary.yml` (or
`.meta.summary.yml`) files the pipelines write, so it is fast, and the
lines are the same as those the pipeline printed at the end of the run.

## Usage

``` r
summarize_results(
  res_dir,
  model = NULL,
  measure = NULL,
  hemi = c("both", "lh", "rh"),
  verbose = TRUE
)
```

## Arguments

- res_dir:

  Path to a results folder: one model's output directory, or a folder
  that contains several of them (in sub-folders).

- model:

  Model folder(s) to show, as in
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md).
  `NULL` (default) shows every model.

- measure:

  Brain measure(s) to show. `NULL` (default) shows them all.

- hemi:

  `"both"` (default), `"lh"` or `"rh"`.

- verbose:

  Logical. Print the overview (default `TRUE`).

## Value

Invisibly, a list of three `data.frame`s:

- `models`: one row per model, measure and hemisphere, with the
  pipeline, formula, number of observations and of vertices (all and
  analysed), and the corrections applied;

- `clusters`: one row per cluster (model, measure, hemi, term, method,
  and the cluster's id, size, area, p-value, peak vertex and region, and
  the range of the coefficients in it), plus, for TFCE, the number of
  its vertices that also pass the maxT correction;

- `fit`: one row per model fit statistic (model, measure, hemi,
  statistic, min, median, max).

## Details

The coverage of a term's clusters is the number of vertices in its
clusters as a percentage of all the vertices of the surface template
(`n_vertices`), the same as the results wizard shows.

Summaries written by earlier versions of `verywise` are read too: their
cluster results are reported under the method that produced them (`mcz`
for 1.3.8 and older).

## See also

[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
and `vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
smry <- summarize_results("path/to/results")
summarize_results("path/to/results", model = c("agesqr", "sexint"),
                  measure = "thickness")
smry$clusters
}
```
