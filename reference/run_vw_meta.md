# Vertex-wise Random-Effects Meta-Analysis Across Studies

This function runs a vertex-wise random-effects meta-analysis across
multiple studies (sites or cohorts). Is expects individual study results
as they are outputted but
[`verywise::run_vw_lmm`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
or by `QDECR`.

## Usage

``` r
run_vw_meta(
  term,
  hemi = c("lh", "rh"),
  measure = "area",
  study_names,
  study_weights = NULL,
  meta_method = "REML",
  meta_pvalue = "knha",
  res_dirs,
  outp_dir = NULL,
  mtc = "mcz",
  fs_template = "fsaverage",
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  mcz_thr = 30,
  cwp_thr = 0.025,
  save_optional_cluster_info = FALSE,
  verbose = TRUE
)
```

## Arguments

- term:

  Character. Name of the model term to visualize (matches entries in
  `stack_names.txt`).

- hemi:

  Character string specifying which hemisphere to analyze. Options:
  `"lh"` (left hemisphere: default), `"rh"` (right hemisphere).

- measure:

  Character. Surface measure, e.g. `'area'`, `'thickness'`, `'volume'`.
  Defaults to `'area'`.

- study_names:

  Character vector of study names (must match the length of `res_dirs`).

- study_weights:

  Numeric vector of study weights (e.g. sample size)

- meta_method:

  Character. Controls meta-analysis method (see `metafor` method
  documentation). Default: "REML" (random-effect meta-analysis), common
  alternatives are "FE" (fixed effect meta-analysis)

- meta_pvalue:

  Character. Controls p-value estimation. Default: "knha" for
  Knapp-Hartung or Hartung-Knapp-Sidik-Jonkman method (that accounts for
  low number of studies).

- res_dirs:

  Character vector. Path to the directories containing vertex-wise
  result files (`*.mgh`) of each study.

- outp_dir:

  Character string specifying the output directory for results. If
  `NULL` (default), creates a "verywise_results" sub-directory in the
  current working directory (not recommended).

- mtc:

  Character vector: multiple testing correction strategy (or
  strategies). Several can be requested in a single run, e.g.
  `mtc = c("mcz", "rft")`, in which case each writes its own output
  maps. Options:

  - `"mcz"` (default) = FreeSurfer Monte Carlo based cluster correction.
    Controls the family-wise error rate at the **cluster** level.
    Requires the pre-computed simulation tables that FreeSurfer only
    ships for `fs_template = "fsaverage"`.

  - `"rft"` = Gaussian random field theory cluster correction. Same
    cluster-level family-wise control as `"mcz"`, but derived
    analytically from the estimated smoothness, so it needs no
    simulation tables and works at **any** `fs_template`.

  - `"fdr"` = Benjamini-Hochberg false discovery rate. Controls the FDR
    at the **vertex** level.

  Note that `"tfce"` is **not** available here: it needs a permutation
  null, which is only affordable in
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md).
  See the section below, and
  `vignette("09-multiple-testing-correction")` for how to choose.

- fs_template:

  Character string specifying the FreeSurfer template for vertex
  registration. Options:

  - `"fsaverage"` (default) = 163842 vertices (highest resolution),

  - `"fsaverage6"` = 40962 vertices,

  - `"fsaverage5"` = 10242 vertices,

  - `"fsaverage4"` = 2562 vertices,

  - `"fsaverage3"` = 642 vertices

  Note that lower resolutions should be only used to downsample the
  brain map, for faster model tuning. The final analyses should also run
  using `fs_template = "fsaverage"` to avoid (small) imprecisions in
  vertex registration and smoothing.

- seed:

  Integer specifying the random seed for reproducibility Default: 3108.

- n_cores:

  Integer specifying the number of CPU cores for parallel processing.
  Default: 1.

- chunk_size:

  Integer specifying the number of vertices processed per chunk in
  parallel operations. Larger values use more memory but may be faster.
  Default: 1000.

- FS_HOME:

  Character string specifying the FreeSurfer home directory. Defaults to
  `FREESURFER_HOME` environment variable.

- mcz_thr:

  Numeric value for the cluster-forming threshold, expressed as \\-10
  \times \log\_{10}(p)\\. Used by both `"mcz"` and `"rft"`. When `"mcz"`
  is requested, only the thresholds FreeSurfer ships simulation tables
  for are accepted (equivalent values are separated by `/`):

  - 13 / 1.3 / 0.05,

  - 20 / 2.0 / 0.01,

  - 23 / 2.3 / 0.005,

  - 30 / 3.0 / 0.001, \\ default

  - 33 / 3.3 / 0.0005,

  - 40 / 4.0 / 0.0001.

  For `"rft"` alone, any value between 10 and 50 is accepted, since the
  threshold is passed straight to `mri_surfcluster --thmin`.

- cwp_thr:

  Numeric value for the cluster-wise p-value threshold (on top of all
  corrections). Must be between 0 and `0.05`, the conventional maximum.
  Use `0.025` when both hemispheres are analyzed (a Bonferroni
  correction for the two tests) and `0.05` for a single hemisphere;
  anything stricter is valid too. Setting it to `0` reports every
  cluster, unpruned. Default: `0.025`.

- save_optional_cluster_info:

  Logical indicating whether to save additional output form
  `mri_surfcluster` call. See
  [`compute_clusters`](https://seredef.github.io/verywise/reference/compute_clusters.md)
  for details. Default: `FALSE`.

- verbose:

  Logical. verbose execution (default: TRUE)

## Value

A named list with three `FBM` objects:

- coef:

  Meta-analytic effect size estimates at each vertex.

- se:

  Meta-analytic standard errors at each vertex.

- p:

  Meta-analytic p-values at each vertex.

Additionally, these are exported as MGH files in the working directory.

## Details

For each vertex, the function loads the effect size and standard error
from each study, computes the variance, and runs a random-effects
meta-analysis using
[`rma`](https://wviechtb.github.io/metafor/reference/rma.uni.html).
Results are saved as Filebacked Big Matrices (FBM) and as MGH files for
downstream neuroimaging analysis.

## Multiple testing correction

Not every pipeline supports every strategy:

|  |  |  |  |
|----|----|----|----|
| **function** | **model** | **`mtc` options** | **default** |
| [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md) | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md) | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md) | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md) | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| `run_vw_meta()` | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md) | federated / distributed linear mixed model | `"fdr"`, and `"mcz"`/`"rft"` with a supplied `fwhm` | `"fdr"` |
| [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md) | voxel-wise linear mixed model | `"fdr"` only, not configurable | `"fdr"` |

`mtc` accepts a **vector**, so several strategies can be combined in one
run (e.g. `mtc = c("mcz", "rft")`); each writes its own output maps.

**Why only some pipelines offer `"tfce"`.** It needs a permutation null,
i.e. the whole statistic map refitted hundreds of times, which is only
affordable where the model is solved in closed form and vectorized over
vertices:
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
and
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md).
The [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)-based
pipelines fit one model per vertex, so the same null would mean hundreds
of thousands of optimizer runs per permutation.

For repeated measures, observations are also not freely exchangeable.
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
handles that with restricted permutation, shuffling within and between
the exchangeability blocks its grouping factor induces (see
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

[`rma`](https://wviechtb.github.io/metafor/reference/rma.uni.html),
[`FBM`](https://privefl.github.io/bigstatsr/reference/FBM-class.html)

## Examples

``` r
if (FALSE) { # dir.exists("study1/results")
run_vw_meta(
  term = "age",
  hemi = "lh",
  measure = "area",
  study_names = c("Study1", "Study2"),
  res_dirs = c("study1/results", "study2/results")
)
}
```
