# Inspect and compare results

A real project rarely stops at one model. You fit a main model, a
sensitivity analysis or two, maybe a linear model next to the mixed one,
each for a few measures and both hemispheres. That is quickly dozens of
result folders and thousands of `.mgh` files. This article shows how to
get an overview of all of them, find the maps you need, and compare
them, without writing a single
[`list.files()`](https://rdrr.io/r/base/list.files.html).

## In a nutshell

``` r

res_dir <- "path/to/results"

# 1. Project overview (like the Welcome page of the verywiseWIZard)
smry <- summarize_results(res_dir)        # prints; returns tables invisibly
summarize_results(res_dir, model = c("agesqr", "sexint"), measure = "thickness")
smry$clusters                             # one row per cluster

# 2. Find maps for ONE measure: a list of [label][lh/rh] file paths
aic <- get_maps(res_dir, "aic", model = c("agesqr", "sexint"), measure = "area")
b   <- get_maps(res_dir, "coef", term = "age", model = c("agesqr", "sexint"), measure = "area")
b   <- get_maps(res_dir, "coef", term = c("age", "sex"), model = "agesqr", measure = "area")
load_mgh(aic$agesqr$lh)                   # load one yourself, if needed

# 3. Compare two maps (paths or vectors)
vw_diff(aic$agesqr, aic$sexint, label_a = "agesqr", label_b = "sexint", cutoffs = c(0, 2))
vw_corr(b$`agesqr/age`, b$`sexint/age`)   # r: lh, rh, both
cl <- get_maps(res_dir, "mcz.clusters", term = "age", model = c("agesqr", "sexint"), measure = "area")
vw_overlap(cl$`agesqr/age`, cl$`sexint/age`) # Dice of two cluster maps
compare_fit(res_dir, model = c("agesqr", "sexint"), measure = "area", map = "aic")
vw_contrast(res_dir, model = "agesqr", term = c("age", "age2"), measure = "area")
```

All of these take the same arguments, named the same way:

| argument | what it is |
|----|----|
| `res_dir` | the results folder: the `outp_dir` of one run, or a folder holding several runs, at any depth |
| `model` | which run(s), by folder (see [below](#models)); `NULL` means all |
| `term` | which model term(s), as written in `stack_names.txt` |
| `measure` | one brain measure, e.g. `"thickness"` |
| `hemi` | `"both"` (default), `"lh"` or `"rh"` |

## What is in my results folder?

[`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
prints, for every model it finds, what was fitted and what came out of
it:

``` r

summarize_results("path/to/results", model = "agesqr", measure = "area", hemi = "lh")
```

    ── agesqr ─────────────────────────────────────────────────────── run_vw_lmm ──
      `~ att + age + age2 + sex + cohort + educm + psych_m + tobacco + age_m + (1 |
      idc) + (1 | site) + (1 | ethn)`
      25064 observations · 30 imputed datasets

      area lh: 143228 of 163842 vertices analysed · correction: mcz
    ℹ MCZ clusters
    • (Intercept): 1 clusters  |  87.4% of surface | 0.5792 [0.2041, 1.0669] * median coef [range]
    • att:         1 clusters  |  70.1% of surface | -0.0014 [-0.0042, 0.0001]
    • age:         3 clusters  |  64.7% of surface | 0.0053 [-0.0126, 0.0246]
    …
    • tobaccoyes:  1 clusters  |   0.3% of surface | -0.0044 [-0.0230, 0.0064]
    • age_m:       7 clusters  |  21.6% of surface | 0.0004 [-0.0005, 0.0015]
    ℹ Model fit
    • Singular model fits: 44 (0%)
    • AIC: -58154.0820 [-119249.4844, -29080.4609] * median [range]
    • Conditional R²: 0.8323 [0.3619, 0.9105]
    • Marginal R²:    0.0657 [0.0099, 0.1983]
    • ICC idc:        0.7892 [0.2621, 0.8892]
    • ICC site:       0.0117 [0.0000, 0.1593]
    • ICC ethn:       0.0155 [0.0008, 0.0649]

For each model:

- **The header**: the model’s folder, and the pipeline that ran it
  (`run_vw_lmm`, `run_vw_lm`, `run_vw_fastlmm`, …).
- **The model**: the formula, the number of observations (or studies, or
  sites) and of imputed datasets.
- **Per measure and hemisphere**: how many vertices were analysed, and
  which corrections were applied. A low-resolution template (anything
  below `fsaverage`) is flagged: fine for tuning a model, not for final
  results.
- **The clusters**: for each cluster-forming correction (`mcz`, `rft`,
  `tfce`), how many clusters each term has, the share of the surface
  they cover (their number of vertices over all vertices of the
  template, as in the verywiseWIZard), and the median and range of the
  term’s coefficients.
- **The model fit**: the same summary the pipeline printed at the end of
  the run (see [Model fit and model
  comparisons](https://seredef.github.io/verywise/articles/10-model-fit-comparison.md)
  for what each statistic means).

Everything is read from the `.model.summary.yml` files the pipelines
write (the [run’s own
record](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.html#run-record)),
so it is fast even for large projects. Summaries written by earlier
versions of `verywise` are read too.

[`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
also returns, invisibly, three tables you can filter, join and plot as
you like:

``` r

smry <- summarize_results("path/to/results", verbose = FALSE)
smry$models    # one row per model, measure and hemisphere
smry$clusters  # one row per cluster: term, method, size, area, p, peak vertex and region, ...
smry$fit       # one row per fit statistic: min, median, max

# e.g. all the significant clusters of one term, largest first
cl <- smry$clusters[smry$clusters$term == "age", ]
cl[order(-cl$size), c("model", "hemi", "method", "size", "p", "peak_ROI")]
```

## Finding maps across models

[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)
returns the paths of one kind of map, for one measure, in one or more
models:

``` r

aic <- get_maps("path/to/results", "aic", model = c("agesqr", "sexint"), measure = "area")
str(aic)
#> List of 2
#>  $ agesqr:List of 2
#>   ..$ lh: chr "path/to/results/main/agesqr/lh.area.aic.mgh"
#>   ..$ rh: chr "path/to/results/main/agesqr/rh.area.aic.mgh"
#>  $ sexint:List of 2
#>   ..$ lh: chr "path/to/results/main/sexint/lh.area.aic.mgh"
#>   ..$ rh: chr "path/to/results/main/sexint/rh.area.aic.mgh"
```

The result is always a list of `[label][lh/rh]`. Model fit maps are
labelled by model (`aic$agesqr`), per-term maps by model and term
(`` b$`agesqr/age` ``). Each element is exactly what the comparison and
plotting functions take, and
[`load_mgh()`](https://seredef.github.io/verywise/reference/load_mgh.md)
reads any one of them into a vector.

### Which models

A model is a folder holding the output of one `run_*` call. Name it by
its path relative to `res_dir` (`"main/agesqr"`), or just by the
folder’s name (`"agesqr"`) when that is unique. Leave `model` out to get
every model that has the map.

### Which terms

Terms are found by their name, so it does not matter that `age` is the
2nd term (`stack2`) of one model and the 3rd of another. `model` and
`term` are paired element by element, and a single value is recycled:

``` r

# The same term in two models: agesqr/age, sexint/age
get_maps(res_dir, "coef", term = "age", model = c("agesqr", "sexint"), measure = "area")

# Two terms of one model: agesqr/age, agesqr/sex
get_maps(res_dir, "coef", term = c("age", "sex"), model = "agesqr", measure = "area")

# Element by element: agesqr/age, sexint/age2
get_maps(res_dir, "coef", term = c("age", "age2"), model = c("agesqr", "sexint"), measure = "area")

# Every combination: build it first
g <- expand.grid(model = c("agesqr", "sexint"), term = c("age", "sex"), stringsAsFactors = FALSE)
get_maps(res_dir, "coef", term = g$term, model = g$model, measure = "area")
```

Leave `term` out to get every term. Combinations that have no file are
left out, with a message saying which.

### Which maps

| `map` | what |
|----|----|
| `"coef"`, `"se"`, `"p"`, `"fdr"` | per term: coefficients, standard errors, p-values, FDR q-values |
| `"tfce.p"`, `"maxt.p"` | per term: TFCE and maxT family-wise p-values |
| `"mcz.clusters"`, `"rft.clusters"`, `"tfce.clusters"` | per term: the significant clusters of each correction (also by their full file suffix, e.g. `"cache.th30.abs.sig.ocn"`) |
| `"aic"`, `"r2c"`, `"r2m"`, `"icc1"`, … | model fit, see [the list per pipeline](https://seredef.github.io/verywise/articles/10-model-fit-comparison.html#model-fit-statistics) |
| `"cov"` | the covariance between two terms, when saved with `save_cov` |

Ask for a map that is not there and the error lists the ones that are.

## Comparing two maps

The comparison functions take two maps, each given as:

- one element of
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
  i.e. a `list(lh = , rh = )` of file paths;
- a `list(lh = , rh = )` of numeric vectors (e.g. your own
  transformation of a map);
- or a single path or vector, for one hemisphere.

### How different? `vw_diff()`

[`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)
subtracts `b` from `a` at every vertex and summarises the difference:

``` r

d <- vw_diff(aic$agesqr, aic$sexint, label_a = "agesqr", label_b = "sexint", cutoffs = c(0, 2))
#> ℹ Difference map: agesqr - sexint (286521 vertices)
#>         Min       Q1   Median     Mean       Q3      Max
#>     -20.922  -15.113  -14.449  -14.082  -13.596   -3.102
#> • agesqr < sexint in 286521 vertices (100%)
#> • agesqr > sexint in 0 vertices (0%)
#> • agesqr << sexint in 286521 vertices (100%) [cut-off: -2]
#> • agesqr >> sexint in 0 vertices (0%) [cut-off: 2]
```

It returns the difference, `list(lh = , rh = )`, ready for
[`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md).
`plot_vw_diff(aic$agesqr, aic$sexint)` does both at once (see [Visualize
results](https://seredef.github.io/verywise/articles/09-visualize-results.md)).

### How similar? `vw_corr()`

[`vw_corr()`](https://seredef.github.io/verywise/reference/vw_corr.md)
is the correlation between two maps across vertices: do they have the
same spatial pattern? For example, is the effect of an exposure (`att`)
distributed the same way with and without its interaction with sex in
the model (where it becomes the effect in the reference group), or in
two cohorts?

``` r

b <- get_maps(res_dir, "coef", term = "att", model = c("agesqr", "sexint"), measure = "area")
vw_corr(b$`agesqr/att`, b$`sexint/att`, label_a = "agesqr", label_b = "sexint")
#> ℹ Correlation (pearson) between agesqr and sexint, over the cortex
#> • lh:   r = 0.939 (143228 vertices)
#> • rh:   r = 0.944 (143293 vertices)
#> • both: r = 0.941 (286521 vertices)
```

It is computed over the vertices where both maps have a value, leaving
out the medial wall (`mask = "none"` keeps it). Use
`method = "spearman"` for a rank correlation, which is less sensitive to
a few extreme vertices.

There is **no p-value**, on purpose: neighbouring vertices are not
independent (the maps are smooth), so the usual test, which assumes as
many independent observations as vertices, would call almost any
correlation significant. Testing spatial correspondence properly needs a
spatial permutation (“spin”) test ([Alexander-Bloch et al.
2018](#ref-alexanderbloch2018)).

### Do the clusters overlap? `vw_overlap()`

[`vw_overlap()`](https://seredef.github.io/verywise/reference/vw_overlap.md)
compares two cluster maps (any `.sig.ocn.mgh` file, from any correction,
or any logical mask) with the Dice coefficient: twice the number of
shared vertices over the total number of vertices in the two, from 0 (no
vertex in common) to 1 (the same vertices).

``` r

cl <- get_maps(res_dir, "mcz.clusters", term = "age", model = c("agesqr", "sexint"), measure = "area")
o <- vw_overlap(cl$`agesqr/age`, cl$`sexint/age`)
attr(o, "jaccard")  # shared over the union
attr(o, "counts")   # vertices in a, in b, in both
```

You can also compare the clusters of two corrections in one model,
e.g. `"mcz.clusters"` with `"tfce.clusters"`.

### Which model fits better? `compare_fit()`

[`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
puts
[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)
and
[`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)
together for model fit maps, with sensible cut-offs (for the AIC,
`c(0, 2)`) and warnings when the comparison is not valid (different
observations, or REML fits with different fixed effects). It returns a
table with one row per hemisphere and cut-off. See [Model fit and model
comparisons](https://seredef.github.io/verywise/articles/10-model-fit-comparison.html#compare-fit)
for how to read it.

### Is one effect larger than another? `vw_contrast()`

[`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
tests, at every vertex, whether two coefficients **of the same model**
differ: is the effect of one exposure larger than that of another, or do
two levels of a factor differ when neither is the reference? The
estimate is $`\beta_a - \beta_b`$, with standard error

``` math
SE(\beta_a - \beta_b) = \sqrt{SE_a^2 + SE_b^2 - 2\,\mathrm{cov}(\beta_a, \beta_b)}.
```

The covariance term is what makes this valid: two estimates from the
same fit are correlated. `verywise` saves it when you ask for it at the
analysis stage, with `save_cov` in
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
or
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md):

``` r

run_vw_lmm(vw_area ~ age + age2 + sex + (1 | id), ..., save_cov = c("age", "age2"))

con <- vw_contrast(res_dir, model = "agesqr", term = c("age", "age2"), measure = "area")
names(con)   # estimate, se, t, p, q: each list(lh = , rh = )
plot_vw_surf(lh = con$t$lh, rh = con$t$rh)
```

Keep in mind:

- It needs the covariance of exactly those two terms. Only one
  covariance is saved per run, and
  [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
  checks that it is the right one.
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md),
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  and the multi-site pipelines do not save it.
- The p-values use the degrees of freedom of the run (or the normal
  distribution when none were recorded). With multiple imputation, the
  covariance is pooled with Rubin’s rules, like the standard errors.
- The result is corrected by FDR only (`q`). For a cluster-wise
  correction, or a contrast of more than two terms, reparameterise the
  model so that the contrast is a term of its own (e.g. recode a factor
  so that one of the two levels is the reference), and run it again.

## Are two coefficient maps “significantly” different?

It depends on which two maps:

1.  **Two terms of one model**:
    [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md),
    above.
2.  **The same term in two independent samples** (e.g. two cohorts, or
    boys and girls fitted separately): at each vertex,
    $`z = (\beta_1 - \beta_2) / \sqrt{SE_1^2 + SE_2^2}`$. You can
    compute it from the `coef` and `se` maps of
    [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md).
    To test whether an effect differs across *many* samples, run a
    meta-analysis and look at the heterogeneity
    ([`run_vw_meta()`](https://seredef.github.io/verywise/articles/07-run-vw-meta-and-fed.md)).
3.  **The same term in two models fitted to the same data** (e.g. with
    and without a covariate): the two estimates are strongly correlated,
    so the formula in (2) is wrong, it ignores the correlation and is
    far too conservative. Either fit one model where the question is a
    term (e.g. an interaction), or use a test designed for nested models
    ([Clogg et al. 1995](#ref-clogg1995)).
4.  **The spatial pattern**, not the values:
    [`vw_corr()`](https://seredef.github.io/verywise/reference/vw_corr.md),
    which describes similarity but does not test it.

## The observations’ values in each cluster

For follow-up analyses,
[`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md)
gives, for every observation (every row of the super-subject matrix,
i.e. each participant and time point), the mean or median of the brain
measure over the vertices of each significant cluster of a term. These
are the observations’ own data, not model estimates, so they can go into
any further model, plot or table. Because they are **individual-level
data**, do not share them as you would share result maps.

``` r

vals <- extract_cluster_values(
  ss_dir = "path/to/ss_directory",   # the super-subject matrix, see save_ss
  res_dir = "path/to/results/agesqr",
  term = "age",
  measure = "thickness",
  hemi = "lh",
  mtc = "mcz",                       # which clusters: "mcz", "rft" or "tfce"
  fun = "mean"                       # or "median"
)
head(vals)  # folder_id, then one column per cluster
```

This needs the super-subject matrix: run the analysis with
`save_ss = TRUE` (or `save_ss = "path/to/ss"`), or build it with
[`build_supersubject()`](https://seredef.github.io/verywise/reference/build_supersubject.md).

## Sharing results

To put your results on GitHub (e.g. to show them in the online
[verywiseWIZard](https://github.com/SereDef/verywise-wizard), or to
share them with co-authors), keep them in a git repository with only the
group-level files tracked.
[`generate_gitignore()`](https://seredef.github.io/verywise/reference/generate_gitignore.md)
prints the lines to add to your `.gitignore`:

``` r

generate_gitignore("path/to/results")
```

The lines ignore everything in the results folder, then let through
only:

- the model summaries (`*.model.summary.yml`, `*.meta.summary.yml`) and
  `stack_names.txt`;
- the coefficient maps (`*.coef.mgh`) and the cluster maps of every
  correction (`*.sig.ocn.mgh`);
- the fit maps in `fit`, by default those the WIZard shows first: `aic`,
  `r2`, `r2adj`, `r2c`, `r2m` and the ICCs;
- the other per-term maps in `include`: none by default; add
  e.g. `include = c("p", "fdr")`, or `c("se", "cov")` for
  [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md);
- the site archives made by
  [`compress_local()`](https://seredef.github.io/verywise/reference/compress_local.md),
  after checking that they hold only site-level sums.

Everything else stays out of the repository, including anything
`verywise` does not recognise. That covers the individual-level data
(super-subject matrices, lists of observation IDs, residuals, phenotype
files) and the large intermediate files (file-backed matrices, TFCE
permutations, logs). The function also sorts the files now in the folder
by these rules and prints how many are kept and what is left out, so you
can check before committing. It doesn’t move or copy any file.

If the results folder is inside a git repository, the lines are written
for the `.gitignore` at its root. Otherwise they are written for a
`.gitignore` in the results folder itself.

------------------------------------------------------------------------

Next article: [Visualize verywise
results](https://seredef.github.io/verywise/articles/09-visualize-results.md)

## References

Alexander-Bloch, Aaron F., Haochang Shou, Siyuan Liu, et al. 2018. “On
Testing for Spatial Correspondence Between Maps of Human Brain Structure
and Function.” *NeuroImage* 178: 540–51.
<https://doi.org/10.1016/j.neuroimage.2018.05.070>.

Clogg, Clifford C., Eva Petkova, and Adamantios Haritou. 1995.
“Statistical Methods for Comparing Regression Coefficients Between
Models.” *American Journal of Sociology* 100 (5): 1261–93.
<https://doi.org/10.1086/230638>.
