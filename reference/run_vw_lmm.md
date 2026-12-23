# Run vertex-wise linear mixed model using [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)

This is the main function for conducting vertex-wise linear mixed model
analyses on brain surface metrics. It will first check use inputs,
prepare the phenotype data(list) and the brain (outcome) data, then it
will fit a linear mixed model at each vertex of the specified hemisphere
(updating a model compiled once with
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)), extract key
statistics and perform multiple testing correction.

The function supports analysis of both single and multiple imputed
datasets. It also automatically handles cortical masking, and provides
several multiple testing strategies: vertex-wise FDR, and cluster-wise
correction using either FreeSurfer's Monte Carlo simulations or Gaussian
random field theory. Several can be combined in a single run, see the
`mtc` argument.

## Usage

``` r
run_vw_lmm(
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
  lmm_control = lme4::lmerControl(calc.derivs = FALSE),
  REML = TRUE,
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  mtc = "mcz",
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

  A model formula object. This should specify a linear mixed model
  `lme4` syntax. The outcome variable should be one of the supported
  brain surface metrics (see Details). Example:
  `vw_thickness ~ age * sex + site + (1|participant_id)`.

- pheno:

  Either a `data.frame`/`tibble` containing the "phenotype" data (i.e.,
  already loaded in the global environment), or a string specifying the
  file path to phenotype data. Supported file formats: .rds, .csv, .txt,
  .sav (SPSS). The data should be in **long** format and it should
  contain all the variables specified in the left-hand side of the
  `formula` (i.e., after the `~`) plus the `folder_id` column.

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

  Optional string (the name of a column in the phenotype data) or
  numeric vector of observation weights, passed to
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) as they are
  (not normalised). In lme4 these are **precision** weights: an
  observation with weight 2 has half the residual variance. They are not
  sampling or inverse-probability weights (IPW): with IPW, `lmer()` does
  not solve the weighted estimating equations, and estimates of
  between-subject effects stay biased. For IPW use
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  with participant-level weights; visit-level (dropout) weights are not
  supported (see the article on weights and missing data). Default:
  `NULL` (no weights).

- lmm_control:

  Optional list (of correct class, resulting from
  [`lme4::lmerControl()`](https://rdrr.io/pkg/lme4/man/lmerControl.html)
  containing control parameters to be passed to
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) (e.g.
  optimizer choice, convergence criteria, see the `?lmerControl`
  documentation for details. Default:
  `lme4::lmerControl(calc.derivs = FALSE)`, which skips the (slow)
  finite-difference gradient and Hessian computed after the optimiser
  has finished. This does not change the estimates or their standard
  errors (for linear mixed models these do not use the Hessian), and
  singular fits and non-zero optimiser return codes are still logged in
  `.issues.log`. What is lost are lme4's "failed to converge
  (max\|grad\|...)" and "nearly unidentifiable" warnings. These are
  often false positives at large sample sizes, but while tuning a model
  it is worth fitting a few vertices (or an ROI) with
  [`lme4::lmerControl()`](https://rdrr.io/pkg/lme4/man/lmerControl.html)
  to check them.

- REML:

  Logical specifying whether to optimize the REML criterion (as opposed
  to the log-likelihood). Default: TRUE. Use `REML = FALSE` if you
  intend to do model comparison (using AIC output).

- seed:

  Integer specifying the random seed for reproducibility Default: 3108.

- n_cores:

  Integer specifying the number of CPU cores for parallel processing.
  Default: 1.

- chunk_size:

  Integer specifying the number of vertices processed per chunk in
  parallel operations. Larger values use more memory but may be faster.
  Default: 1000.

- mtc:

  Character vector: multiple testing correction strategy (or
  strategies). Several can be requested in a single run, e.g.
  `mtc = c("mcz", "rft")`, in which case each writes its own output
  maps. Options:

  - `"mcz"` (default) = FreeSurfer Monte Carlo based cluster correction.
    Controls the family-wise error rate at the **cluster** level.
    Requires the pre-computed simulation tables that FreeSurfer only
    ships for `fs_template = "fsaverage"`.

  - `"rft"` = Gaussian random field theory cluster correction. Tests the
    same cluster-level hypothesis as `"mcz"`, with an analytical
    approximation based on the estimated smoothness instead of a
    simulation, so it needs no tables and runs at **any** `fs_template`.
    The approximation needs a smoothness well above the vertex spacing,
    so results on coarse templates are exploratory.

  - `"fdr"` = Benjamini-Hochberg false discovery rate. Controls the FDR
    at the **vertex** level.

  Note that `"tfce"` is **not** available here: it needs a permutation
  null, which is only affordable in
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md).
  See the section below, and
  `vignette("11-multiple-testing-correction")` for how to choose.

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
  (`<hemi>.<measure>.cov.mgh`, with the two terms recorded in the model
  summary), for later analysis:
  [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
  uses it to test the difference between the two terms, and it is what
  simple slopes need.

- verbose:

  Logical indicating whether to display progress messages. Default:
  `TRUE`.

## Value

A named list of file-backed matrices
([bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects), also written to disk as `.mgh` maps:

- `coef`, `se`, `p`:

  Pooled estimates, standard errors and p-values, one row per
  fixed-effect term (`stack<i>` in the file names, see
  `stack_names.txt`).

- `mfit`:

  Fit statistics, one row each, in this order: singular fit (0/1,
  `.singular.mgh`), AIC (`.aic.mgh`), conditional R\\^2\\ (`.r2c.mgh`),
  marginal R\\^2\\ (`.r2m.mgh`), then one ICC per random-effect term
  (`.icc1.mgh`, ...). Averaged across imputed datasets.

- `resid`:

  Marginal residuals \\y - X\hat\beta\\, one row per observation
  (averaged across imputed datasets), used to estimate the smoothness.

plus the results of the requested multiple testing correction(s) (e.g.
`mcz_clust`).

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

**Statistical Approach:** The function uses
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) for
mixed-effects modeling, enabling analysis of longitudinal and
hierarchical data. The model is built once and re-optimised at every
vertex: variance components and fixed effects are fully re-estimated
each time, and all of `lmm_control` is honoured. Fixed effects are
tested with Wald t statistics on the residual degrees of freedom of the
model
([`stats::df.residual()`](https://rdrr.io/r/stats/df.residual.html), as
`mice` does), combined into the Barnard-Rubin degrees of freedom when
imputed datasets are pooled. This is not a Satterthwaite or
Kenward-Roger correction, so p-values are somewhat liberal in small
samples (Luke, 2017). The smoothness used by the cluster-wise correction
is estimated from the *marginal* residuals, \\y - X\hat\beta\\, see the
multiple testing correction section.

**Multiple Imputation:** The function automatically detects and handles
multiple imputed datasets (created with `mice` or similar packages),
pooling results according to Rubin's rules. Fit statistics (e.g. AIC,
R\\^2\\) and residuals are averaged across imputed datasets. The
averaged AIC is a descriptive summary, not a formal model comparison:
its penalty does not account for the missing information. To compare a
few candidate models formally, use pooled Wald or likelihood-ratio tests
(e.g. [`mice::D1()`](https://amices.org/mice/reference/D1.html),
[`mice::D3()`](https://amices.org/mice/reference/D3.html)) on a region
of interest or peak vertex.

**Parallel processing:** The `verywise` package employs a carefully
designed parallelization strategy to maximize computational efficiency
while avoiding the performance penalties associated with nested
parallelization. Left and right cortical hemispheres are processed
sequentially by default. Parallel processing of the two hemispheres
(and/or different metrics, models) should be handled by the user (e.g.,
using SLURM job arrays or similar, see vignette on parallelization).
Within each hemisphere, vertices are divided into chunks of size
`chunk_size` and processed in parallel across `n_cores` workers (when
`n_cores > 1`). When multiple imputed datasets are present, these are
processed sequentially within each vertex.

Note that, on some systems, implicit parallelism in low-level matrix
algebra libraries (BLAS/LAPACK) can interfere with explicit
parallelization. If you feel like processing is taking too long, I
recommend disabling these implicit threading libraries before starting
R. For example:


    export OPENBLAS_NUM_THREADS=1
    export OMP_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export VECLIB_MAXIMUM_THREADS=1
    export NUMEXPR_NUM_THREADS=1

Also note that using a very large number of cores (e.g. \>120) may
sometimes cause worker initialization or other issues (e.g. R parallel
processes limits)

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

- For reproducibility, always specify a `seed`.

## Multiple testing correction

Not every pipeline supports every strategy:

|  |  |  |  |
|----|----|----|----|
| **function** | **model** | **`mtc` options** | **default** |
| [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md) | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md) | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| `run_vw_lmm()` | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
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
and
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md).
The [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)-based
pipelines fit one model per vertex, so the same null would mean hundreds
of thousands of optimizer runs per permutation.

For repeated measures, observations are also not freely exchangeable.
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
handles that with restricted permutation, shuffling within and between
the exchangeability blocks its grouping factor induces.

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
which is why `"tfce"` stays out.

**Why `"mcz"` is not always available in practice.** It needs the Monte
Carlo simulation tables that FreeSurfer only ships for `fsaverage`. At a
lower-resolution `fs_template` there is nothing to look up, so
`verywise` falls back to `"rft"`, which tests the same cluster-wise
hypothesis with a Gaussian random field approximation instead of a
simulation. The approximation needs a smoothness (FWHM) well above the
vertex spacing (about 0.7 mm at `fsaverage`, 1.5 at `fsaverage6`, 2.9 at
`fsaverage5`, 5.7 at `fsaverage4` and 10.6 at `fsaverage3`), so results
on the coarsest templates are exploratory. The substitution is reported
at runtime, and the outputs name the method that actually ran
(`rft_clust`, `*.grf.*`, and `multiple_testing_correction` in the model
summary).

**Choosing the cluster-forming threshold.** The Monte Carlo and random
field methods assume a Gaussian spatial autocorrelation. In Greve &
Fischl (2018) they kept the false positive rate near 5% for thickness
and volume with a cluster-forming threshold of p \< 0.001
(`mcz_thr = 30`), or p \< 0.005 with FWHM \> 10 mm. For surface area
they needed both p \< 0.001 and FWHM \> 10 mm; at more liberal
thresholds the rate rose to 20-30%. Permutation-based correction
(`"tfce"`) makes no such assumption.

**Smoothness of mixed models.** The smoothness is estimated from the
marginal residuals, \\y - X\hat\beta\\, which keep the (smooth)
subject-level deviations. This is what drives the statistic of
between-subject terms; for within-subject terms it overestimates the
smoothness, which is conservative.

**Two hemispheres.** Each call analyses one hemisphere. The default
cluster-wise threshold (`cwp_thr = 0.025`) and the default TFCE
threshold (`tfce_control(p = 0.025)`) are 0.05 Bonferroni-corrected for
the two hemispheres. The FDR correction counts the vertices of the
template's cortex mask, so the number of tests is the same for every
model.

**What is recorded.** Each correction writes its own maps (see
`vignette("11-multiple-testing-correction")` for the file names). TFCE
writes `.tfce.p.mgh`, `.maxt.p.mgh` and `.tfce.sig.ocn.mgh` for the
terms in `tfce_control(terms = )`, plus the permutation null
(`.tfce.perm.rds`) with `save_optional_cluster_info = TRUE`. The
`.model.summary.yml` file reports:

- `multiple_testing_correction`: the corrections actually applied;

- `cluster_correction`: the settings of each cluster-forming method that
  ran (`mcz`, `rft`, `tfce`);

- `results`: one entry per term, with `coef_summary` and, for each
  cluster-forming method that ran on that term, `n_<method>_clusters`
  and (when there are clusters) `<method>_cluster_summary`, one row per
  cluster. The TFCE rows give the vertex with the largest \|t\| as
  `peak_id`, and the number of the cluster's vertices that are
  significant on their own (`maxt.p <= p`) as `n_maxt_sig`. `peak_id` is
  numbered from 0, as in FreeSurfer, for every method.

See `vignette("11-multiple-testing-correction")` for how to choose
between them.

Greve, D.N. & Fischl, B. (2018). False positive rates in surface-based
anatomical analysis. *NeuroImage*, 171, 6-14.
[doi:10.1016/j.neuroimage.2017.12.072](https://doi.org/10.1016/j.neuroimage.2017.12.072)

## References

Luke, S.G. (2017). Evaluating significance in linear mixed-effects
models in R. *Behavior Research Methods*, 49(4), 1494-1502.
[doi:10.3758/s13428-016-0809-y](https://doi.org/10.3758/s13428-016-0809-y)

Barnard, J. & Rubin, D.B. (1999). Small-sample degrees of freedom with
multiple imputation. *Biometrika*, 86(4), 948-955.
[doi:10.1093/biomet/86.4.948](https://doi.org/10.1093/biomet/86.4.948)

## See also

[`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md),
which builds the model from scratch at every vertex,
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
for a closed-form random-intercept model, and
`vignette("03-run-vw-lmm", package = "verywise")` for detailed usage
examples.

## Author

Serena Defina, 2024.

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic cortical thickness analysis
results <- run_vw_lmm(
  formula = vw_thickness ~ age + sex + site + (1|participant_id),
  pheno = "path/to/phentype/data", # or data.frame object
  subj_dir = "/path/to/freesurfer/subjects",
  outp_dir = "/path/to/output",
  hemi = "lh",
  n_cores = 4)
} # }
```
