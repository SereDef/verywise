# Running vertex-wise linear models

Not every study needs a *multilevel* model. If you have one brain scan
per participant, and no clustering you need to account for
(e.g. different sites, scanners or sub-populations), a plain **linear
model** is the right tool. And it is a *lot* faster :)

This article covers `run_vw_lm`, the single-level counterpart of
[`run_vw_lmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md).
As always, you’ll need the package loaded first:

``` r

library(verywise)
```

## Run a vertex-wise linear model

The call looks just like `run_vw_lmm`, minus the random effects:

``` r

# Run a vertex-wise linear model
run_vw_lm(
  formula = vw_thickness ~ sex * age + site,  # model formula (no random terms)
  pheno = "path/to/phenotype/data.csv",       # or an R object already in memory
  subj_dir = "/path/to/freesurfer/subjects",  # Pre-processed brain data location
  outp_dir = "/path/to/output",               # Where you want to store results
  hemi = "lh",                                # (default) or "rh": which hemisphere
  n_cores = 4                                 # number of cores for parallel processing
)
```

Everything around the model is the same as in the mixed-model pipeline:
inputs are validated, the super-subject matrix is built, non-cortical
and empty vertices are dropped, and results are written to `outp_dir` as
`.mgh` files (see [Output](#verywise-output) below).

## Main arguments

##### `formula`

A model formula, using standard [`stats::lm`
syntax](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html):
interactions (`sex * age`), polynomials (`poly(age, 2)`),
transformations (`log(icv)`) and so on all work. Random-effect terms do
not (see above).

The **outcome** must be one of the FreeSurfer surface metrics supported
by `verywise`, prefixed by `vw_` (e.g. `vw_thickness`, `vw_area`,
`vw_volume`). The full list is in the [LMM
article](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#formula).

##### `pheno`

The phenotype data, either an R object already in your environment or a
path to a `rds` / `csv` / `txt` / `sav` file. Both **single datasets**
and **multiply imputed datasets** are supported (see [Multiple
imputation](#multiple-imputation) below).

The data must contain one row per observation (i.e. one row per
`folder_id`), all variables in `formula`, and the `folder_id` column
itself. See the [Data format
article](https://seredef.github.io/verywise/articles/01-format-data.md).

> *Note*
>
> : rows with missing values in any model variable are dropped, exactly
> as `lm` would. `run_vw_lm` tells you how many, and errors out if the
> missing-data pattern differs between imputed datasets.

##### `subj_dir`

Path to the FreeSurfer data directory, following the `verywise`
directory structure ([Data format
article](https://seredef.github.io/verywise/articles/01-format-data.md)).

##### `hemi`

Hemisphere to analyse: `"lh"` (default) or `"rh"`. Run the function
twice for a whole-brain analysis (see [this
article](https://seredef.github.io/verywise/articles/04-run-slurm-array.md)
for tips on automating that).

##### `pvalue_method`

How *p*-values are computed. This argument is specific to `run_vw_lm`:

- `"t"` (default): the **exact** residual degrees of freedom of the
  model ($`n - p`$) are known for a single-level model, so the
  *t*-distribution is used directly. With multiply imputed data, the
  Barnard-Rubin adjustment is applied on top.
- `"t-as-z"`: the normal approximation used elsewhere in `verywise`
  (where exact degrees of freedom are *not* available, see the [note on
  p-values in the LMM
  article](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#a-note-on-p-values)).

Stick with the default unless you need to reproduce output from another
tool. The normal approximation is anti-conservative in small samples,
and here there is simply no reason to settle for it.

## Other arguments

These are all optional, and behave exactly as in
[`run_vw_lmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#other-arguments):
**`outp_dir`**, **`fs_template`**, **`folder_id`**, **`n_cores`**,
**`weights`**, **`seed`**, **`save_ss`**, **`apply_cortical_mask`**,
**`tolerate_surf_not_found`**, **`chunk_size`**, **`FS_HOME`**,
**`fwhm`**, **`mcz_thr`**, **`cwp_thr`**,
**`save_optional_cluster_info`**, **`save_residuals`** and
**`verbose`**.

Two of them are worth a second look here:

- **`weights`**: a string (column name in `pheno`) or numeric vector of
  observation weights, e.g. inverse-probability weights. This turns the
  fit into a *weighted* least squares, computed in exactly the same
  closed form. Weights must be strictly positive. The weights you used
  are recorded in the output summary (see [Output](#verywise-output)),
  so you can always tell afterwards whether a results folder came from a
  weighted fit.

- **`chunk_size`**: the number of vertices solved per matrix product
  (default `1000`). Larger chunks mean fewer, bigger matrix operations:
  unlike in the mixed-model pipeline, raising this can genuinely speed
  things up — at the cost of memory.

And two more that are shared with the other pipelines but not covered in
the LMM article:

- **`mtc`**: the multiple testing correction strategy, or several of
  them: `"mcz"` (FreeSurfer Monte Carlo cluster-wise correction;
  default), `"rft"` (Gaussian random field theory, which needs no
  simulation files and so works at any `fs_template`), `"fdr"` (False
  Discovery Rate) and `"tfce"` (threshold-free cluster enhancement,
  available only in this single-level pipeline). Pass a vector to
  compute more than one, e.g. `mtc = c("mcz", "rft")`. Note that `"mcz"`
  requires a working FreeSurfer installation and the template-specific
  simulation files, while the others do not. See [the multiple testing
  article](https://seredef.github.io/verywise/articles/09-multiple-testing-correction.md).

- **`save_cov`**: a pair of fixed-effect term names,
  e.g. `c("age", "sexMale")`. When given, the covariance between those
  two coefficients is saved per vertex, which is what you need to
  compute **simple slopes** (or any other linear combination of
  coefficients) afterwards.

## Multiple imputation

Just like `run_vw_lmm`, `run_vw_lm` detects multiply imputed data (a
`mids` object or a list of data frames) and pools the per-dataset
estimates with **Rubin’s rules**. The pooling happens vertex-wise and is
vectorized across each chunk, so analysing *m* imputed datasets costs
roughly *m* times the matrix algebra and nothing more.

Because a single-level model has a known complete-data degrees of
freedom, the pooled *t*-statistics also get the **Barnard-Rubin**
small-sample adjustment (with `pvalue_method = "t"`), so your *p*-values
account both for the uncertainty added by imputation and for the size of
your sample. Residuals and model fit statistics are averaged across
imputations.

> *Note*
>
> : the missing-data pattern must be the same in every imputed dataset
> (it should be, if they came from the same imputation model).
> `run_vw_lm` stops with an error rather than silently pooling models
> fitted to different numbers of observations.

## `verywise` output

The output directory looks just like the [mixed-model
output](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#verywise-output):
one set of `.mgh` maps per fixed-effect term (`coef`, `se`, `p` and,
with `mtc = "mcz"`, the significant clusters), plus `stack_names.txt`
mapping stack numbers to term names, and a `model.summary.yml` with a
human-readable summary of the run.

The **model fit** maps differ from the mixed-model ones, since there are
no random effects to partition variance over. Instead of singular fits,
ICC and marginal/conditional R², you get:

| File | Statistic |
|----|----|
| `<hemi>.<measure>.r2.mgh` | R², the proportion of variance explained |
| `<hemi>.<measure>.r2adj.mgh` | Adjusted R², penalized for the number of terms |
| `<hemi>.<measure>.sigma.mgh` | Residual standard deviation |
| `<hemi>.<measure>.aic.mgh` | AIC, for comparing model specifications |

All four are computed exactly as
[`summary.lm()`](https://rdrr.io/r/stats/summary.lm.html) and
[`AIC()`](https://rdrr.io/r/stats/AIC.html) would, so they are directly
comparable with anything you fit by hand. You can map them with the
[plotting
functions](https://seredef.github.io/verywise/articles/05-visualize-results.md)
to see, for instance, which cortical regions your predictors actually
explain.

The `model.summary.yml` file also carries three fields that are specific
to the linear model, and that make a results folder self-documenting:

| Field | Meaning |
|----|----|
| `model_type` | `linear model`, so you can tell which pipeline produced these maps |
| `residual_df` | the exact residual degrees of freedom ($`n - p`$) used for the *p*-values |
| `pvalue_method` | `t` or `t-as-z` (see [`pvalue_method`](#pvalue_method) above) |
| `weights` | `none`, or the source of your weights plus their effective sum and range |

> *Note*
>
> : `weights` reports the weights *after* incomplete observations were
> dropped, so its sum matches `n_observations_effective` rather than the
> rows of your input data.

## *The more you know*:

### Why this is so much faster?

In a single-level model the design matrix `X` is *identical at every
vertex*, only the outcome changes. So instead of (re)fitting one model
per vertex, `run_vw_lm` solves the normal equations in closed form,
computing the expensive part (`(X'WX)^-1 X'W`) just *once*, and
obtaining coefficients for a whole chunk of vertices with a single
matrix product.

There is no optimizer, no convergence to worry about, and no per-vertex
model object to build and throw away.

This makes the model fitting itself roughly two orders of magnitude
faster than `run_vw_lmm`. On a test dataset of 100 observations and
~2500 vertices, fitting takes ~0.16 seconds.

> *Note*
>
> : because the solution is exact, no vertex can “fail to converge”.
> Vertices whose brain data contain non-finite values are skipped and
> listed in the `.issues.log` file; everything else gets an answer.

### Comparison with `QDECR`

`run_vw_lm` is a re-implementation of `QDECR::qdecr_fastlm`, aka it uses
the same closed-form least squares strategy.

On a simulated dataset of 100 participants and ~150,000 cortical
vertices, both functions selected exactly the same vertices and yield
identical coefficients and SEs (and t-values). However, *the
**P-values** (and consequently the clusters) will differ slightly*.

This is because `qdecr_fastlm` hard-codes a complete-data degrees of
freedom of `1e7` (effectively a normal approximation) regardless of your
actual sample size. This is (slightly) anti-conservative (gives p-values
that are too small), so `run_vw_lm` uses the exact residual df instead.
This identical to the approach used by
[`mice::pool()`](https://amices.org/mice/reference/pool.html) (for MI
datasets).

With very large sample sizes or setting `pvalue_method = "t-as-z"` in
`run_vw_lm` the gap between the two packages will be minimal.

One more difference in the p-value maps is that `verywise` floors *p* at
`2^-149` to keep -log10(*p*) finite, `QDECR` does not. This affects only
vertices that are already significant beyond any threshold you would
use.

`run_vw_lm` is about 1.8x faster end-to-end (median of **~16s** against
**~29s** on a 100 samples, single core test).

## 

Related articles: [Inspect and *visualize* verywise
results](https://seredef.github.io/verywise/articles/05-visualize-results.md)
· [Model fit and model
comparisons](https://seredef.github.io/verywise/articles/07-model-fit-comparison.md)
· [Running vertex-wise linear mixed
models](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md)
