# Run a vertex-wise linear mixed model in closed form (fast)

Fits a vertex-wise linear mixed model with **one random intercept**,
solving it in closed form and vectorized over vertices rather than
calling [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) once
per vertex. For the common `vw_thickness ~ ... + (1 | id)` design this
makes it dramatically faster than
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
and it is the only mixed-model pipeline that can offer permutation-based
correction (`mtc = "tfce"`).

The price is generality: random slopes, nested and crossed random
effects are **not** supported and are rejected rather than approximated.
Use
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
for those.

## Usage

``` r
run_vw_fastlmm(
  formula,
  pheno,
  subj_dir,
  outp_dir = NULL,
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  apply_cortical_mask = TRUE,
  folder_id = "folder_id",
  tolerate_surf_not_found = 20,
  REML = TRUE,
  lambda_search = NULL,
  pvalue_method = c("t", "t-as-z"),
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  mtc = "mcz",
  tfce_control = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  fwhm = 10,
  mcz_thr = 30,
  cwp_thr = 0.025,
  save_optional_cluster_info = FALSE,
  save_ss = FALSE,
  save_residuals = FALSE,
  verbose = TRUE
)
```

## Arguments

- formula:

  A model formula with exactly one random intercept, in `lme4` syntax.
  The outcome should be a supported brain surface metric (see
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)).
  Example: `vw_thickness ~ age * sex + site + (1 | id)`.

- pheno:

  A `data.frame`/`tibble` with the phenotype data (in **long** format),
  a (list of) imputed dataset(s), or a path to a file. See
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).

- subj_dir:

  Character string: path to the FreeSurfer data directory.

- outp_dir:

  Character string: output directory for results.

- hemi:

  Character string: `"lh"` (default) or `"rh"`.

- fs_template:

  Character string specifying the FreeSurfer template, see
  [`count_vertices()`](https://seredef.github.io/verywise/reference/count_vertices.md).
  Default: `"fsaverage"`.

- apply_cortical_mask:

  Logical, whether to exclude non-cortical vertices. Default: `TRUE`.

- folder_id:

  Character string naming the column in `pheno` holding the subject
  directory names. Default: `"folder_id"`.

- tolerate_surf_not_found:

  Integer: how many missing surface files to tolerate. Default: `20L`.

- REML:

  Logical. Optimize the restricted likelihood (`TRUE`, default) or the
  likelihood. Use `REML = FALSE` if you intend to compare models by AIC.

- lambda_search:

  Settings for the variance-ratio (\\\lambda = \tau^2/\sigma^2\\)
  search: a
  [`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
  object, a named `list` of its arguments (`grid`, `n_refine`,
  `n_refine_rounds`), or `NULL` (default) for the defaults. See Details.

- pvalue_method:

  Either `"t"` (default), using the residual degrees of freedom, or
  `"t-as-z"` (the normal approximation
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
  uses).

- seed:

  Integer random seed. Default: 3108.

- n_cores:

  Integer number of CPU cores. Default: 1.

- chunk_size:

  Integer number of vertices per chunk. Default: 1000.

- mtc:

  Character vector: multiple testing correction strategy (or
  strategies), see the section below. Unlike the other mixed-model
  pipelines this one **does** support `"tfce"`. Default: `"mcz"`.

- tfce_control:

  Settings for `mtc = "tfce"`, built with
  [`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md).
  Required when `"tfce" %in% mtc`.

- FS_HOME:

  Character string: the FreeSurfer home directory.

- fwhm:

  Numeric smoothing kernel full-width half-maximum of the input
  surfaces. Default: 10.

- mcz_thr:

  Numeric cluster-forming threshold, as \\-10 \times \log\_{10}(p)\\.
  Default: 30 (i.e. p \< 0.001).

- cwp_thr:

  Numeric cluster-wise p-value threshold, in \[0, 0.05\]. Default:
  0.025.

- save_optional_cluster_info:

  Logical, see
  [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md).

- save_ss:

  Logical or character: whether (and where) to keep the super-subject
  matrix. Default: `FALSE`.

- save_residuals:

  Logical, whether to save the residual matrix. Default: `FALSE`.

- verbose:

  Logical. Default: `TRUE`.

## Value

A named `list` of
[bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects: pooled `coef`, `se`, `p`, the fit statistics `mfit` (variance
ratio, ICC, \\\sigma^2\\, \\\tau^2\\ and AIC) and `resid`, plus one
container per requested correction. Results are also written to disk in
`.mgh` format.

## Details

**How it works.** With a single random intercept the marginal covariance
is block diagonal, \\V = \sigma^2 (I + \lambda ZZ')\\, and its inverse
has the same shape. The whole fit at a given \\\lambda\\ then reduces to
*group sufficient statistics* of the design and the brain data, so a
chunk of vertices is solved with a handful of matrix products. Only the
single variance ratio \\\lambda\\ has to be searched for, which is done
on a grid and then refined by bracket narrowing (see
[`chunk_fastlmm()`](https://seredef.github.io/verywise/reference/chunk_fastlmm.md)).

This is the same algebra that powers the federated pipeline
([`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)),
generalized from study sites to arbitrary grouping factors.

**Tuning the variance-ratio search.** The defaults need no attention in
normal use. `lambda_search` groups the three knobs that change them:

    # Grid only, no refinement: faster, but leaves a few percent of
    # discretisation error on the variance components
    lambda_search = vw_lambda_search(n_refine_rounds = 0)

    # A plain named list works too, and is completed with the defaults
    lambda_search = list(grid = seq(0, 5, by = 0.01))

`grid` is the coarse pass that locates the optimum; `n_refine` is how
many points each refinement round places inside the winning bracket, and
`n_refine_rounds` how many times that narrowing repeats. Precision is
multiplicative in the rounds while the cost is only additive, which is
why both are exposed rather than one.
[`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
has the full account, including when changing them is worth it (rarely)
and when the grid itself needs widening.

**Agreement with `lme4`.** Fixed effects and their standard errors agree
with
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
to within a few tenths of a percent, and the variance components to
about one percent, which is orders of magnitude inside their own
sampling uncertainty. The residual difference is the discretization of
\\\lambda\\; raise `n_refine_rounds` in `lambda_search` if you need
more, though see
[`vw_lambda_search()`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
for why that is unlikely to matter.

**Not supported.** Observation weights: there is deliberately no
`weights` argument, because the closed form assumes \\V = \sigma^2(I +
\lambda ZZ')\\ and per-observation weights break that block structure.
Any random-effect structure other than a single intercept is rejected
with a pointer to
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
which supports both.

## Multiple testing correction

Not every pipeline supports every strategy:

|  |  |  |  |
|----|----|----|----|
| **function** | **model** | **`mtc` options** | **default** |
| [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md) | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| `run_vw_fastlmm()` | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md) | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md) | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md) | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md) | federated / distributed linear mixed model | `"fdr"`, and `"mcz"`/`"rft"` with a supplied `fwhm` | `"fdr"` |
| [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md) | voxel-wise linear mixed model | `"fdr"` only, not configurable | `"fdr"` |

`mtc` accepts a **vector**, so several strategies can be combined in one
run (e.g. `mtc = c("mcz", "rft")`); each writes its own output maps.

**Why only some pipelines offer `"tfce"`.** It needs a permutation null,
i.e. the whole statistic map refitted hundreds of times, which is only
affordable where the model is solved in closed form and vectorized over
vertices:
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
and `run_vw_fastlmm()`. The
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)-based pipelines
fit one model per vertex, so the same null would mean hundreds of
thousands of optimizer runs per permutation.

For repeated measures, observations are also not freely exchangeable.
`run_vw_fastlmm()` handles that with restricted permutation, shuffling
within and between the exchangeability blocks its grouping factor
induces (see
[`vw_perm_blocks()`](https://seredef.github.io/verywise/reference/vw_perm_blocks.md)).

**Why the cluster-wise methods are restricted in two pipelines.**
[`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md)
works on volumes, while the machinery here is surface-based (`mris_fwhm`
and `mri_surfcluster`), so they are unavailable there.
[`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
only ever sees per-site sufficient statistics, never individual-level
data, so it cannot *estimate* a smoothness: no site fits a model
locally, so the residuals `mris_fwhm` measures are never computed
anywhere. It accepts one through its `fwhm` argument instead, and then
corrects clusters normally. Nothing can be permuted there either way,
which is why `"tfce"` stays out (see `MTC_TFCE_SUPPORT`).

**Why `"mcz"` is not always available in practice.** It needs the Monte
Carlo simulation tables that FreeSurfer only ships for `fsaverage`. At a
lower-resolution `fs_template` there is nothing to look up, so
`verywise` falls back to `"rft"`, which derives the same cluster-level
inference analytically and needs no tables. The substitution is reported
at runtime, and the outputs name the method that actually ran
(`rft_clust`, `*.grf.*`, and `multiple_testing_correction` in the model
summary).

See `vignette("09-multiple-testing-correction")` for how to choose
between them.

## See also

[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
for the general (`lme4`) mixed model,
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
for single-level models, and
`vignette("09-multiple-testing-correction")`.

## Author

Serena Defina, 2026.
