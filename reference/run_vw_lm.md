# Run vertex-wise linear model

This is the main function for conducting vertex-wise **single-level**
linear model analyses on brain surface metrics. It will first check user
inputs, prepare the phenotype data(list) and the brain (outcome) data,
then fit a linear model at each vertex of the specified hemisphere,
extract key statistics and perform multiple testing correction.

The function supports analysis of both single and multiple imputed
datasets. It also automatically handles cortical masking, and provides
several multiple testing strategies: vertex-wise FDR, and cluster-wise
correction using either FreeSurfer's Monte Carlo simulations or Gaussian
random field theory. Several can be combined in a single run, see the
`mtc` argument.

`run_vw_lm` is the `verywise` counterpart of `QDECR::qdecr_fastlm` and
it uses the same (very fast) closed-form strategy: see Details. If your
model contains random effects (e.g. repeated measures of the same
participant), use
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
instead.

## Usage

``` r
run_vw_lm(
  formula,
  pheno,
  subj_dir,
  outp_dir = NULL,
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  apply_cortical_mask = TRUE,
  folder_id = "folder_id",
  tolerate_surf_not_found = 20,
  weights = NULL,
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
  save_cov = NULL,
  verbose = TRUE
)
```

## Arguments

- formula:

  A model formula object specifying a (single-level) linear model, i.e.
  [`stats::lm`](https://rdrr.io/r/stats/lm.html) syntax. The outcome
  variable should be one of the supported brain surface metrics (see
  Details). Example: `vw_thickness ~ age * sex + site`. Random-effect
  (`lme4`-style) terms are not allowed here.

- pheno:

  Either a `data.frame`/`tibble` containing the "phenotype" data (i.e.,
  already loaded in the global environment), or a string specifying the
  file path to phenotype data. Supported file formats: .rds, .csv, .txt,
  .sav (SPSS). The data should contain all the variables specified in
  the right-hand side of the `formula` (i.e., after the `~`) plus the
  `folder_id` column.

- subj_dir:

  Character string specifying the path to FreeSurfer data directory.
  Must follow the verywise directory structure (see package vignette for
  details).

- outp_dir:

  Character string specifying the output directory for results. If
  `NULL` (default), creates a "verywise_results" sub-directory in the
  current working directory (not recommended).

- hemi:

  Character string specifying which hemisphere to analyze. Options:
  `"lh"` (left hemisphere: default), `"rh"` (right hemisphere).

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

- apply_cortical_mask:

  Logical indicating whether to exclude non-cortical vertices from
  analysis. Default: `TRUE` (recommended).

- folder_id:

  Character string specifying the column name in `pheno` that contains
  subject directory names of the input neuroimaging data (e.g.
  "sub-001_ses-baseline" or "site1/sub-010_ses-F1"). These are expected
  to be nested inside `subj_dir`. Default: `"folder_id"`.

- tolerate_surf_not_found:

  Integer indicating how many brain surface files listed in `folder_id`
  can be missing from `subj_dir`. If the number of missing or corrupted
  files is `> tolerate_surf_not_found` execution will stop. Default:
  `20L`.

- weights:

  Optional string or numeric vector of weights for the linear model. You
  can use this argument to specify inverse-probability weights. If this
  is a string, the function will look for a column with that name in the
  phenotype data. Note that these are not normalized or standardized in
  any way, but they must be strictly positive. Default: `NULL` (no
  weights, i.e. ordinary least squares).

- pvalue_method:

  Character string specifying how p-values are computed:

  - `"t"` (default) = t-distribution, using the exact residual degrees
    of freedom of the model (and the Barnard-Rubin adjustment when
    multiple imputed datasets are pooled).

  - `"t-as-z"` = normal approximation (this is what
    [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
    uses, where exact degrees of freedom are not available).

- seed:

  Integer specifying the random seed for reproducibility Default: 3108.

- n_cores:

  Integer specifying the number of CPU cores for parallel processing.
  Default: 1.

- chunk_size:

  Integer specifying the number of vertices processed per chunk in
  parallel operations. Larger values use more memory but are typically
  faster (the whole chunk is solved with a single set of matrix
  products). Default: 1000.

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

  - `"tfce"` = threshold-free cluster enhancement. Controls the
    family-wise error rate at the **vertex** level, using a permutation
    null built from your own data rather than an assumed random field,
    and needs no cluster-forming threshold. The most sensitive option
    for spatially extended effects, and the only one that both localises
    to a vertex and controls FWE – but it costs a permutation run per
    term, so it also needs `tfce_control`. Only available in this
    (single-level) pipeline, see Details.

  This is the only pipeline that offers `"tfce"`, see the section below.
  `vignette("09-multiple-testing-correction")` covers how to choose.

- tfce_control:

  Settings for `mtc = "tfce"`, built with
  [`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md).
  Required when `"tfce" %in% mtc`, ignored otherwise. At minimum name
  the term(s) to correct, e.g. `vw_tfce_control(terms = "age")`.

- FS_HOME:

  Character string specifying the FreeSurfer home directory. Defaults to
  `FREESURFER_HOME` environment variable.

- fwhm:

  Numeric value specifying the full-width half-maximum for smoothing
  kernel. Default: 10.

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
  [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md)
  for details. Default: `FALSE`.

- save_ss:

  Logical indicating whether to save the super-subject matrix ("ss") as
  an .rds file that can be then re-used in future analyses. This can
  also be a character string specifying the directory where ss should be
  saved. When `TRUE`, the ss matrix will be saved in `<outp_dir>/ss` by
  default. Default: `FALSE`.

- save_residuals:

  Logical indicating whether to save the residuals.mgh file. Default:
  `FALSE`.

- save_cov:

  Character vector of two fixed effect term names or `NULL`. When
  specified, the covariance between the two terms is extracted and saved
  for later analysis (e.g. simple slopes).

- verbose:

  Logical indicating whether to display progress messages. Default:
  `TRUE`.

## Value

A list of file-backed matrices
([bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects) containing pooled coefficients, SEs, p-values, model fit
statistics (\\R^2\\, adjusted \\R^2\\, residual SD and AIC) and
residuals. Each cluster-wise correction requested in `mtc` adds one
further element of cluster numbers: `mcz_clust` for `"mcz"` and
`rft_clust` for `"rft"`. Results are also automatically saved to disk in
.mgh format.

## Details

**Supported Brain Surface Metrics:** The outcome specified in `formula`
should be a brain surface metric among:

- `vw_thickness` - Cortical thickness

- `vw_area` - Cortical surface area (white surface)

- `vw_area.pial` - Cortical surface area (pial surface)

- `vw_curv` - Mean curvature

- `vw_jacobian_white` - Jacobian determinant (white surface)

- `vw_pial` - Pial surface coordinates

- `vw_pial_lgi` - Local gyrification index (pial surface)

- `vw_sulc` - Sulcal depth

- `vw_volume` - Gray matter volume

- `vw_w_g.pct` - White/gray matter intensity ratio

- `vw_white.H` - Mean curvature (white surface)

- `vw_white.K` - Gaussian curvature (white surface)

**Statistical Approach:** Because the design matrix \\X\\ is identical
at every vertex, the (weighted) least squares solution is computed in
closed form and the expensive parts are pre-computed **once** by
[`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md):

\$\$\hat{\beta} = (X'WX)^{-1}X'WY\$\$

Here \\Y\\ holds a whole *chunk* of vertices (one column per vertex), so
thousands of models are fitted with a handful of matrix products instead
of one [`lm()`](https://rdrr.io/r/stats/lm.html) call per vertex (see
[`chunk_lm()`](https://seredef.github.io/verywise/reference/chunk_lm.md)).
This is the same strategy used by `QDECR::qdecr_fastlm` and it makes
this function roughly two orders of magnitude faster than
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).

Note that, unlike
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
no vertex-wise model can fail to converge here: the solution is exact.
Vertices whose brain data contain non-finite values are skipped and
logged to the `.issues.log` file.

**Multiple Imputation:** The function automatically detects and handles
multiple imputed datasets (created with `mice` or similar packages),
pooling results according to Rubin's rules (see
[`vw_pool_fast()`](https://seredef.github.io/verywise/reference/vw_pool_fast.md)).

**Parallel processing:** Left and right cortical hemispheres are
processed sequentially by default. Parallel processing of the two
hemispheres (and/or different metrics, models) should be handled by the
user (e.g., using SLURM job arrays or similar, see vignette on
parallelization). Within each hemisphere, vertices are divided into
chunks of size `chunk_size` and processed in parallel across `n_cores`
workers (when `n_cores > 1`). When multiple imputed datasets are
present, these are processed sequentially within each chunk.

Note that, on some systems, implicit parallelism in low-level matrix
algebra libraries (BLAS/LAPACK) can interfere with explicit
parallelization. Since this function is almost entirely matrix algebra,
you may actually want to leave BLAS threading **on** and set
`n_cores = 1`, or disable the implicit threading libraries before
starting R and use `n_cores > 1`. For example:


    export OPENBLAS_NUM_THREADS=1
    export OMP_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export VECLIB_MAXIMUM_THREADS=1
    export NUMEXPR_NUM_THREADS=1

**Output Files:** Results are saved in FreeSurfer-compatible .mgh format
for visualization using `verywise` plotting functions
([`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md),[`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)...),
the [verywiseWIZard](https://github.com/SereDef/verywise-wizard),
FreeView or other neuroimaging software.

## Note

- Ensure FreeSurfer is properly installed and the `FREESURFER_HOME`
  environment variable is set.

- Large datasets may require substantial memory. Consider adjusting
  `chunk_size` and `n_cores` based on your system specifications.

## Multiple testing correction

Not every pipeline supports every strategy:

|  |  |  |  |
|----|----|----|----|
| **function** | **model** | **`mtc` options** | **default** |
| `run_vw_lm()` | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md) | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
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
vertices: `run_vw_lm()` and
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

[`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md)
and
[`chunk_lm()`](https://seredef.github.io/verywise/reference/chunk_lm.md)
for the computational core,
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
for (multi-level) linear mixed models.

## Author

Serena Defina, 2026.
