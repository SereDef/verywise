# Run vertex-wise linear model

This is the main function for conducting vertex-wise **single-level**
linear model analyses on brain surface metrics. It will first check user
inputs, prepare the phenotype data(list) and the brain (outcome) data,
then fit a linear model at each vertex of the specified hemisphere,
extract key statistics and perform multiple testing correction.

The function supports analysis of both single and multiple imputed
datasets. It also automatically handles cortical masking, and provides
two multiple testing strategies: FDR or cluster-wise correction using
FreeSurfer's Monte Carlo simulation approach.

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
  mtc = c("mcz", "fdr"),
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

  Character string: multiple testing correction strategy. Options:
  `"mcz"` (FreeSurfer MonteCarlo-based cluster correction: default),
  `"fdr"` (False Discovery Rate).

- FS_HOME:

  Character string specifying the FreeSurfer home directory. Defaults to
  `FREESURFER_HOME` environment variable.

- fwhm:

  Numeric value specifying the full-width half-maximum for smoothing
  kernel. Default: 10.

- mcz_thr:

  Numeric value for the Monte Carlo simulation threshold. Any of the
  following are accepted (equivalent values are separated by `/`):

  - 13 / 1.3 / 0.05,

  - 20 / 2.0 / 0.01,

  - 23 / 2.3 / 0.005,

  - 30 / 3.0 / 0.001, \\ default

  - 33 / 3.3 / 0.0005,

  - 40 / 4.0 / 0.0001.

- cwp_thr:

  Numeric value for cluster-wise p-value threshold (on top of all
  corrections). This should be set to `0.025` when both hemispheres are
  analyzed, and `0.05` for single hemisphere analyses. Default: `0.025`.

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
residuals. Results are also automatically saved to disk in .mgh format.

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

## See also

[`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md)
and
[`chunk_lm()`](https://seredef.github.io/verywise/reference/chunk_lm.md)
for the computational core,
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
for (multi-level) linear mixed models.

## Author

Serena Defina, 2026.
