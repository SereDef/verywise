# Extracting and visualizing `verywise` results

All done with the analyses? That was a handful, you must be hungry for
some brain maps.

There are two main ways to visualize `verywise` results:

- directly in R, using the `verywise` plotting functions
- in your browser, using the `verywiseWIZard` web application

To get an overview of your results, find maps across models, or compare
them (differences, correlations, cluster overlap, model fit), see
[Inspect and compare
results](https://seredef.github.io/verywise/articles/08-inspect-results.md).

## Visualizing results

### `verywiseWIZard`: interactive visualization app

To inspect and plot your results, you can use our interactive web
application,
[verywiseWIZard](https://github.com/SereDef/verywise-wizard). You can
run this locally or try it out
[here](https://seredef-verywise-wizard.share.connect.posit.cloud/).

Note: if you are using the online version of the WIZard, with results
hosted on GitHub, use
[`generate_gitignore()`](https://seredef.github.io/verywise/reference/generate_gitignore.md)
so that the repository holds only the group-level results, and no
individual-level data (see [sharing
results](https://seredef.github.io/verywise/articles/08-inspect-results.html#sharing)).

### Plotting directly in `verywise`

If you are in no mood to move or upload results around, you can just
stay where you are and use generate plots directly from R using
`verywise`.

Note however that these plotting functions rely on Python-based surface
visualization under the hood, so you will need `reticulate` installed
and Python installed.

The main plotting helpers are:

- [`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md)
  for plotting (thresholded) beta/coefficient maps (more info below)
- [`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)
  for plotting the vertex-wise difference between two maps, e.g. the AIC
  of two models, or the coefficients of the same term in two models (see
  [Plotting the difference between two maps](#plot-diff) below).
- [`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md)
  a more flexible / customizable lower-level function, if you want more
  direct control over what gets plotted and how.

You can use these functions in R, but they are Python wrappers, so they
will require the `reticulate` package installed.

The most common function used is
[`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md).
It takes a `verywise` results directory, locates the coefficient map for
a term of interest, optionally applies a threshold, and renders the
result on a brain surface either interactively (HTML) or as a PNG.

``` r

plot_vw_map(
  res_dir = "/path/to/output",
  term = "age",
  measure = "area", 
  hemi = "both",                # (default) or "lh", "rh" for single hemisphere
  surface = "pial",             # or "inflated"
  threshold = "fdr<0.05",
  to_file = NULL,               # interactive visualization or static output
  # --- optional arguments ---
  title = "Effect of age on Surface Area",
  fs_template = "fsaverage",
  fs_home = "/path/to/FREESURFER_HOME", # uses local maps which is quicker than downloading and caching
  # outline_rois = c("entorhinal", "precuneus") # TODO: not yet available (coming!)
)
```

The `threshold` argument controls which parts of the beta map are shown.
Common choices include:

- **`"cws"`**: cluster-wise significant vertices (default), assuming
  cluster correction was computed during the analysis.
- **`"fdr<0.05"`**: an FDR-corrected significance level, assuming
  FDR-adjusted p-values were calculated at the analysis stage. Note, use
  whatever threshold you like (e.g. `"fdr<0.001"`), we’ll do the rest.
- **`"tfce<0.05"`** or **`"maxt<0.05"`**: the vertex-level family-wise
  error p-values from `mtc = "tfce"`.
- **`"p<0.001"`**: uncorrected p-values (exploration only).
- **`"cws_mcz"`** or **`"cws_rft"`**: a specific cluster-wise method,
  when a run produced both.
- **A numeric value**, e.g. `0.001`: interpreted as a raw coefficient
  (absolute) threshold
- **`NULL`**: no masking at all.

In practice, `"cws"` is often the most interpretable option for final
figures, while numeric thresholds can be useful during early
exploration.

When `to_file = NULL` (the default), `verywise` will open an interactive
3D brain visualization in the RStudio Viewer or in your default browser.
You can then play with this, rotate the brains, zoom in certain regions,
and when you hover over the map, get information about each vertex value
and the DK region it is in.

This can be saved as an HTML file, but often, for manuscripts, reports,
or slide decks, you may prefer a “static” image. In that case, provide a
file path to `to_file`, for
example:`to_file = path/to/figures/age_area_cws.png`

This produces a static image in which all views of the brain are visible
at once, which is usually easier to share and reproduce.

![Static output of plot_vw_map(): eight views of the cortical surface
(left and right lateral, dorsal, anterior, left and right medial,
ventral, posterior) showing the association between cortical thickness
and attention score in the Generation R cohort. Significant vertices are
coloured on a red-to-blue scale from +0.0048 to -0.0048, with
non-significant vertices left grey.](img/05-example-png.png)

The `title`, `cmap` and colorbar arguments are yours to set, so the same
call produces a figure you can drop straight into a manuscript. Here is
a one-sided effect, plotted on the pial surface with a sequential
palette and a density plot of the coefficient distribution alongside the
colorbar:

![Static output of plot_vw_map(): eight views of the cortical surface
showing the association between cortical surface area and ADHD symptoms.
The effect is negative throughout, so the colour scale runs from 0 to
-0.0045 in blues and purples, with non-significant vertices left grey. A
density plot beside the colorbar shows how the coefficients are
distributed.](img/att.agesqr.area.pial.png)

## Plotting the difference between two maps

`plot_vw_diff(a, b)` subtracts map `b` from map `a` at every vertex,
prints a short summary of the difference (like
[`vw_diff()`](https://seredef.github.io/verywise/articles/08-inspect-results.html#compare))
and plots it. The two maps can be anything with one value per vertex.
The easiest way to get them is
[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
which finds a map by name across the models in a results folder (see
[Finding maps across
models](https://seredef.github.io/verywise/articles/08-inspect-results.html#get-maps)).
Each element it returns is a `list(lh = , rh = )` of file paths, which
is exactly what
[`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)
takes as `a` and `b`.

The examples below use a results folder with two models of surface area,
`agesqr` and `sexint`, e.g. two `outp_dir`s inside `path/to/results`.

### Where does one model fit better? (AIC)

``` r

res_dir <- "path/to/results"

aic <- get_maps(res_dir, "aic", model = c("agesqr", "sexint"), measure = "area")
names(aic)
#> [1] "agesqr" "sexint"

plot_vw_diff(
  aic$agesqr, aic$sexint,
  label_a = "agesqr", label_b = "sexint",
  cmap = "RdBu_r", vmin = -10, vmax = 10,  # symmetric, so 0 is the midpoint
  colorbar_label = "AIC difference"
)
```

The map shows AIC(`agesqr`) − AIC(`sexint`). **Negative** values (blue
with `"RdBu_r"`) are vertices where `agesqr` fits better, and
**positive** values (red) are where `sexint` does. Set `vmin` and `vmax`
symmetrically, so that 0 sits in the middle of a diverging colour map.
Otherwise the colours tell you little about which model wins where.

Small AIC differences mean little. A common rule of thumb is to only
take $`|\Delta AIC| > 2`$ seriously. To show only those vertices,
compute the difference with
[`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)
and pass a mask to
[`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md):

``` r

d <- vw_diff(aic$agesqr, aic$sexint, label_a = "agesqr", label_b = "sexint",
             cutoffs = c(0, 2))

plot_vw_surf(
  lh = d$lh, rh = d$rh,
  lh_mask = !is.na(d$lh) & abs(d$lh) > 2,   # TRUE = shown
  rh_mask = !is.na(d$rh) & abs(d$rh) > 2,
  cmap = "RdBu_r", vmin = -10, vmax = 10,
  title = "AIC: agesqr \u2212 sexint (|difference| > 2)"
)
```

AIC maps are only comparable when both models were fitted to the same
observations (and, for mixed models fitted with REML, have the same
fixed effects).
[`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
checks this for you, and gives the same summary as a table. See [Model
fit and model
comparisons](https://seredef.github.io/verywise/articles/10-model-fit-comparison.html#compare-fit).

### How does a term change between two models? (coefficients)

The same works for any per-term map. For example, here is how much the
coefficient of `age` changes when you go from `agesqr` to `sexint`:

``` r

b <- get_maps(res_dir, "coef", term = "age", model = c("agesqr", "sexint"),
              measure = "area")
names(b)
#> [1] "agesqr/age" "sexint/age"

plot_vw_diff(
  b[["agesqr/age"]], b[["sexint/age"]],
  label_a = "age (agesqr)", label_b = "age (sexint)",
  cmap = "RdBu_r", vmin = -0.002, vmax = 0.002,
  colorbar_label = "difference in coefficient"
)
```

Per-term maps are named `"<model>/<term>"`. Terms are matched by name,
so it doesn’t matter that `age` may sit at a different stack number in
each model. You can also pair different terms,
e.g. `term = c("age", "age2"), model = c("agesqr", "sexint")`, or two
terms of the same model, e.g. `term = c("age", "sex"), model = "agesqr"`
(see the [pairing
rules](https://seredef.github.io/verywise/articles/08-inspect-results.html#get-maps)).

Keep in mind that this map is **descriptive**. It shows *where* and *by
how much* the estimate moves, for example after adding a covariate or an
interaction. It is not a test of whether the two coefficients differ.
For that, see [Are two coefficient maps “significantly”
different?](https://seredef.github.io/verywise/articles/08-inspect-results.html#significant-difference).
For two terms of the *same* model,
[`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
gives you the vertex-wise test.

Also note that a coefficient can change meaning between models. In a
model with a `sex * age` interaction, for example, the `age` coefficient
is the age effect in the reference sex, not the average one. A
difference map then mixes “the estimate changed” with “the estimate
means something else”. Make sure the two coefficients answer the same
question before you compare them.

## Plotting on an HPC cluster

If you want to render plots directly on an HPC cluster (e.g. Snellius),
this is possible but you will need a working browser backend such as
Chrome or Chromium (kaleido default works well) and a virtual display
such as `Xvfb`.

You will have to set up an Xvfb process **before** starting R (e.g. in
your job script or in the shell before launching R). For example, on
Snellius, I do:

``` sh
module load 2025
module load Xvfb/21.1.18-GCCcore-14.2.0

Xvfb :99 -screen 0 1280x1024x24 &
export DISPLAY=:99
sleep 1  # give Xvfb time to start
```

For troubleshooting, you can use the helper
[`plot_sitrep()`](https://seredef.github.io/verywise/reference/plot_sitrep.md).

## Extracting cluster values

To take the values of the significant clusters into further analyses,
see
[`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md)
in [Inspect and compare
results](https://seredef.github.io/verywise/articles/08-inspect-results.html#cluster-values).

------------------------------------------------------------------------

Next article: [Model fit and model
comparisons](https://seredef.github.io/verywise/articles/10-model-fit-comparison.md)
