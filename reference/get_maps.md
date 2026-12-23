# Find result maps across models

Returns the paths of one kind of map (e.g. the AIC, or the coefficients
of a term) for one or more models in a results folder, ready to be
compared with
[`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md),
[`vw_corr()`](https://seredef.github.io/verywise/reference/vw_corr.md)
or
[`vw_overlap()`](https://seredef.github.io/verywise/reference/vw_overlap.md),
plotted with
[`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md)
or
[`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md),
or loaded with
[`load_mgh()`](https://seredef.github.io/verywise/reference/load_mgh.md).

A "model" is a folder holding the output of one `run_*` call (its
`outp_dir`). `res_dir` can be one such folder or a project folder with
several, at any depth.

## Usage

``` r
get_maps(
  res_dir,
  map,
  model = NULL,
  term = NULL,
  measure,
  hemi = c("both", "lh", "rh")
)
```

## Arguments

- res_dir:

  Path to a results folder: one model's output directory, or a folder
  that contains several of them (in sub-folders).

- map:

  The map to find. For model fit maps, the suffix of the file: `"aic"`,
  `"r2"`, `"r2adj"`, `"sigma"`
  ([`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md));
  `"aic"`, `"r2c"`, `"r2m"`, `"icc1"`, ..., `"singular"`
  ([`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md));
  `"lambda"`, `"icc"`, `"r2c"`, `"r2m"`, `"aic"`
  ([`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)).
  For per-term maps: `"coef"`, `"se"`, `"p"`, `"fdr"`, `"tfce.p"`,
  `"maxt.p"`, and the cluster maps, by their full suffix (e.g.
  `"cache.th30.abs.sig.ocn"`) or as `"mcz.clusters"`, `"rft.clusters"`
  or `"tfce.clusters"`. An unknown name is an error that lists the maps
  available.

- model:

  Model folder(s), as paths relative to `res_dir` (e.g. `"main/agesqr"`)
  or, when unique, by folder name (`"agesqr"`). `NULL` (default) means
  every model that has the map.

- term:

  Model term(s), as in `stack_names.txt`, for the per-term maps. `NULL`
  (default) means every term. Ignored for model fit maps.

- measure:

  The brain measure (e.g. `"thickness"`, `"area"`), one value.

- hemi:

  `"both"` (default), `"lh"` or `"rh"`.

## Value

A named list, one element per map found, each a list with elements `lh`
and `rh` holding the file paths (`NULL` for a hemisphere that was not
asked for or is missing). Model fit maps are named after the model
(`"m1"`), per-term maps after the model and term (`"m1/age"`).

## Details

`model` and `term` are paired element by element, and a single value is
recycled:

- `term = "age", model = c("m1", "m2")`: `age` in both models;

- `term = c("age", "sex"), model = "m1"`: both terms of `m1`;

- `term = c("age", "age2"), model = c("m1", "m2")`: `age` in `m1` and
  `age2` in `m2`.

For every combination, use
[`expand.grid()`](https://rdrr.io/r/base/expand.grid.html) first.
Combinations without a file are left out, with one message. A term is
found by its name, so it does not matter that it is stored under a
different stack number in each model.

## See also

[`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
for an overview of what a folder contains, and
`vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
res_dir <- "path/to/results"
aic <- get_maps(res_dir, "aic", model = c("agesqr", "sexint"),
                measure = "area")
b <- get_maps(res_dir, "coef", term = "age", model = c("agesqr", "sexint"),
              measure = "area")
load_mgh(aic$agesqr$lh)
}
```
