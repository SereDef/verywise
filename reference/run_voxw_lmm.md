# Run voxel-wise linear mixed model using `lme4::lmer()`

This is is the main function for conducting voxel-wise linear mixed
model analyses on brain morphology. It will first check use inputs,
prepare the phenotype data(list) and fit a linear mixed model with
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) at each voxel.

The function supports analysis of both single and multiple imputed
datasets. –TODO– It also automatically handles roi masking.

Multiple testing correction here is **false discovery rate only, and not
configurable**: unlike the surface pipelines there is no `mtc` argument.
The cluster-wise methods rely on FreeSurfer's surface tools (`mris_fwhm`
and `mri_surfcluster`), which do not apply to volumes, and
threshold-free cluster enhancement would need voxel (rather than vertex)
adjacency. See the section below for what the other pipelines offer.

## Usage

``` r
run_voxw_lmm(
  formula,
  pheno,
  ss_file,
  outp_dir = NULL,
  brain_template = NULL,
  apply_mask = NULL,
  weights = NULL,
  lmm_control = lme4::lmerControl(calc.derivs = FALSE),
  REML = TRUE,
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  save_residuals = FALSE,
  verbose = TRUE
)
```

## Arguments

- formula:

  A model formula object. This should specify a linear mixed model
  `lme4` syntax. The outcome variable should be one of the supported
  brain surface metrics (see Details). Example:
  `vw_value ~ age * sex + site + (1|participant_id)`.

- pheno:

  Either a `data.frame`/`tibble` containing the "phenotype" data (i.e.,
  already loaded in the global environment), or a string specifying the
  file path to phenotype data. Supported file formats: .rds, .csv, .txt,
  .sav (SPSS). The data should be in **long** format and it should
  contain all the variables specified in the left-hand side of the
  `formula` (i.e., after the `~`) –TODO: no checking done so far– plus
  the `obs_id` column.

- ss_file:

  A path to the super-subject matrix file (observations by voxels). The
  rows are assumed in the same order as the phenotype. .csv formats are
  currently supported.

- outp_dir:

  Character string specifying the output directory for results. If
  `NULL` (default), creates a "results" sub-directory in the current
  working directory (not recommended).

- brain_template:

  Integer (required): the number of voxels, i.e. the number of columns
  of `ss_file` to analyse. Volumetric data have no FreeSurfer surface
  template, hence this is not called `fs_template` as in the vertex-wise
  pipelines.

- apply_mask:

  Optional logical vector with one element per voxel (i.e. of length
  `brain_template`): only voxels marked `TRUE` are analysed. Default:
  `NULL` (analyse all voxels). Unlike `apply_cortical_mask` in the
  vertex-wise pipelines (a switch for the FreeSurfer cortex mask), this
  is the mask itself.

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

- save_residuals:

  Logical indicating whether to keep the residual matrix (as a
  [bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
  backing file in `outp_dir`). Default: `FALSE`.

- verbose:

  Logical indicating whether to display progress messages. Default:
  `TRUE`.

  **Statistical Approach:** The function uses
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) for
  mixed-effects modeling, enabling analysis of longitudinal and
  hierarchical data. Fixed effects are tested with Wald t statistics on
  the residual degrees of freedom of the model (Barnard-Rubin degrees of
  freedom when imputed datasets are pooled), and corrected for multiple
  testing with the Benjamini-Hochberg false discovery rate (written to
  the `*.fdr.mgh` maps).

  **Multiple Imputation:** The function automatically detects and
  handles multiple imputed datasets (created with `mice` or similar
  packages), pooling results according to Rubin's rules. Fit statistics
  (e.g. AIC, R\\^2\\) and residuals are averaged across imputed
  datasets. The averaged AIC is a descriptive summary, not a formal
  model comparison: its penalty does not account for the missing
  information. To compare a few candidate models formally, use pooled
  Wald or likelihood-ratio tests (e.g.
  [`mice::D1()`](https://amices.org/mice/reference/D1.html),
  [`mice::D3()`](https://amices.org/mice/reference/D3.html)) on a region
  of interest or peak vertex.

  **Parallel processing:** The `verywise` package employs a carefully
  designed parallelization strategy to maximize computational efficiency
  while avoiding the performance penalties associated with nested
  parallelization. Parallel processing of multiple models should be
  handled by the user (e.g., using SLURM job arrays or similar, see
  vignette on parallelisation). Within a single run_voxw_lmm call,
  voxels are divided into chunks of size `chunk_size` and processed in
  parallel across `n_cores` workers (when `n_cores > 1`). When multiple
  imputed datasets are present, these are processed sequentially within
  each voxel.

  Note that, on some systems, implicit parallelism in low-level matrix
  algebra libraries (BLAS/LAPACK) can interfere with explicit
  parallelization. If you feel like processing is taking too long, I
  recommend disabling these implicit threading libraries before
  starting R. For example:


      export OPENBLAS_NUM_THREADS=1
      export OMP_NUM_THREADS=1
      export MKL_NUM_THREADS=1
      export VECLIB_MAXIMUM_THREADS=1
      export NUMEXPR_NUM_THREADS=1

  Also note that using a very large number of cores (e.g. \>120) may
  sometimes cause worker initialization or other issues (e.g. R parallel
  processes limits)

  **Output Files:** Results are saved in –TODO– format for visualization
  with –TODO–

## Value

A named list of file-backed matrices
([bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects), also written to disk as `.mgh` volumes:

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

The FDR-corrected p-values are written as `.fdr.mgh` volumes.

## Note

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
| [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md) | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md) | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md) | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md) | federated / distributed linear mixed model | `"fdr"`, and `"mcz"`/`"rft"` with a supplied `fwhm` | `"fdr"` |
| `run_voxw_lmm()` | voxel-wise linear mixed model | `"fdr"` only, not configurable | `"fdr"` |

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
`run_voxw_lmm()` works on volumes, while the machinery here is
surface-based (`mris_fwhm` and `mri_surfcluster`), so they are
unavailable there.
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

## See also

[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
its vertex-wise counterpart.

## Author

Serena Defina, 2026.
