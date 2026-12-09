# =============================================================================
# run_vw_lm(): vertex-wise single-level linear models (closed-form OLS/WLS),
# with the brain measure as outcome or as predictor.
#
# Exported:
#   run_vw_lm()
# =============================================================================

#' @title Run vertex-wise linear model
#'
#' @description
#' This is the main function for conducting vertex-wise **single-level** linear
#' model analyses on brain surface metrics. It will first check user inputs,
#' prepare the phenotype data(list) and the brain (outcome) data, then fit a
#' linear model at each vertex of the specified hemisphere, extract key
#' statistics and perform multiple testing correction.
#'
#' The function supports analysis of both single and multiple imputed datasets.
#' It also automatically handles cortical masking, and provides several
#' multiple testing strategies: vertex-wise FDR, and cluster-wise correction
#' using either FreeSurfer's Monte Carlo simulations or Gaussian random field
#' theory. Several can be combined in a single run, see the `mtc` argument.
#'
#' `run_vw_lm` is the `verywise` counterpart of `QDECR::qdecr_fastlm` and it
#' uses the same (very fast) closed-form strategy: see Details.
#' If your model contains random effects (e.g. repeated measures of the same
#' participant), use [run_vw_lmm()] instead.
#'
#' @param formula A model formula object specifying a (single-level) linear
#'   model, i.e. `stats::lm` syntax. It must include exactly one of the
#'   supported brain surface metrics (see Details), either as the **outcome**,
#'   e.g. `vw_thickness ~ age * sex + site`, or as the **exposure**, e.g.
#'   `bmi ~ vw_thickness + age + sex` (see "Brain as exposure" below).
#'   Random-effect (`lme4`-style) terms are not allowed here.
#' @param pheno Either a `data.frame`/`tibble` containing the
#'   "phenotype" data (i.e., already loaded in the global environment), or a
#'   string specifying the file path to phenotype data. Supported file formats:
#'   .rds, .csv, .txt, .sav (SPSS).
#'   The data should contain all the variables specified in the right-hand side
#'   of the `formula` (i.e., after the `~`) plus the `folder_id` column.
#' @param subj_dir Character string specifying the path to FreeSurfer data
#'   directory. Must follow the verywise directory structure (see package
#'   vignette for details).
#' @param outp_dir Character string specifying the output directory for results.
#'   If `NULL` (default), creates a "verywise_results" sub-directory in the
#'   current working directory (not recommended).
#' @param hemi Character string specifying which hemisphere to analyze.
#'   Options: `"lh"` (left hemisphere: default), `"rh"` (right hemisphere).
#' @param fs_template Character string specifying the FreeSurfer template for
#'   vertex registration. Options:
#'   \itemize{
#'   \item `"fsaverage"` (default) = 163842 vertices (highest resolution),
#'   \item `"fsaverage6"` = 40962 vertices,
#'   \item `"fsaverage5"` = 10242 vertices,
#'   \item `"fsaverage4"` = 2562 vertices,
#'   \item `"fsaverage3"` = 642 vertices
#'   }
#'   Note that lower resolutions should be only used to downsample the brain
#'   map, for faster model tuning. The final analyses should also run using
#'   `fs_template = "fsaverage"` to avoid (small) imprecisions in vertex
#'   registration and smoothing.
#' @param apply_cortical_mask Logical indicating whether to exclude non-cortical
#'   vertices from analysis. Default: `TRUE` (recommended).
#' @param folder_id Character string specifying the column name in `pheno`
#'   that contains subject directory names of the input neuroimaging data
#'   (e.g. "sub-001_ses-baseline" or "site1/sub-010_ses-F1"). These are expected
#'   to be nested inside `subj_dir`.
#'   Default: `"folder_id"`.
#' @param tolerate_surf_not_found Integer indicating how many brain surface
#'   files listed in `folder_id` can be missing from `subj_dir`. If
#'   the number of missing or corrupted files is ` > tolerate_surf_not_found `
#'   execution will stop.
#'   Default: `20L`.
#' @param weights Optional string or numeric vector of weights for the linear
#'   model (weighted least squares). If this is a string, the function will
#'   look for a column with that name in the phenotype data. They must be
#'   strictly positive and are not rescaled. With inverse probability (or other
#'   sampling) weights, use `se_type = "robust"`: see "Weights" in Details.
#'   Default: `NULL` (no weights, i.e. ordinary least squares).
#' @param se_type `"model"` (default) for the usual model-based standard
#'   errors, or `"robust"` for sandwich standard errors that do not assume a
#'   correct error variance: HC1 (as `sandwich::vcovHC(type = "HC1")`) or, with
#'   `se_cluster`, cluster-robust CR1 (as `sandwich::vcovCL()`). Use robust
#'   standard errors with sampling or inverse probability weights, whose
#'   model-based standard errors are wrong, and for repeated measures. Not
#'   available with `mtc = "tfce"`. See "Weights" in Details.
#' @param se_cluster `NULL` (default), or the name of the phenotype column whose
#'   values define the clusters of the cluster-robust standard errors (e.g.
#'   `"participant_id"` with repeated measures). The t-tests then use the
#'   number of clusters minus one as degrees of freedom. Requires
#'   `se_type = "robust"`.
#' @param pvalue_method Character string specifying how p-values are computed:
#'   \itemize{
#'   \item `"t"` (default) = t-distribution, using the exact residual degrees of
#'     freedom of the model (and the Barnard-Rubin adjustment when multiple
#'     imputed datasets are pooled).
#'   \item `"t-as-z"` = normal approximation (infinite degrees of freedom).
#'   }
#' @param seed Integer specifying the random seed for reproducibility
#'   Default: 3108.
#' @param n_cores Integer specifying the number of CPU cores for parallel
#'   processing.
#'   Default: 1.
#' @param chunk_size Integer specifying the number of vertices processed per
#'   chunk in parallel operations. Larger values use more memory but are
#'   typically faster (the whole chunk is solved with a single set of matrix
#'   products).
#'   Default: 1000.
#' @param mtc Character vector: multiple testing correction strategy (or
#'   strategies). Several can be requested in a single run, e.g.
#'   `mtc = c("mcz", "rft")`, in which case each writes its own output maps.
#'   Options:
#'   \itemize{
#'   \item `"mcz"` (default) = FreeSurfer Monte Carlo based cluster correction.
#'     Controls the family-wise error rate at the **cluster** level. Requires
#'     the pre-computed simulation tables that FreeSurfer only ships for
#'     `fs_template = "fsaverage"`.
#'   \item `"rft"` = Gaussian random field theory cluster correction. Tests
#'     the same cluster-level hypothesis as `"mcz"`, with an analytical
#'     approximation based on the estimated smoothness instead of a
#'     simulation, so it needs no tables and runs at **any** `fs_template`.
#'     The approximation needs a smoothness well above the vertex spacing, so
#'     results on coarse templates are exploratory.
#'   \item `"fdr"` = Benjamini-Hochberg false discovery rate. Controls the FDR
#'     at the **vertex** level.
#'   \item `"tfce"` = threshold-free cluster enhancement. Controls the
#'     family-wise error rate at the **vertex** level, using a permutation null
#'     built from your own data rather than an assumed random field, and needs
#'     no cluster-forming threshold. The most sensitive option for spatially
#'     extended effects, and the only one that both localises to a vertex and
#'     controls FWE -- but it costs a permutation run per term, so it also needs
#'     `tfce_control`. Only available in this (single-level) pipeline, see
#'     Details.
#'   }
#'   This is the only pipeline that offers `"tfce"`, see the section below.
#'   `vignette("09-multiple-testing-correction")` covers how to choose.
#' @param tfce_control Settings for `mtc = "tfce"`, built with
#'   [tfce_control()]. Required when `"tfce" %in% mtc`, ignored otherwise.
#'   At minimum name the term(s) to correct, e.g.
#'   `tfce_control(terms = "age")`.
#' @param FS_HOME Character string specifying the FreeSurfer home directory.
#'   Defaults to `FREESURFER_HOME` environment variable.
#' @param fwhm Numeric value specifying the full-width half-maximum for
#'   smoothing kernel. Default: 10.
#' @param mcz_thr Numeric value for the cluster-forming threshold, expressed as
#' \eqn{-10 \times \log_{10}(p)}. Used by both `"mcz"` and `"rft"`.
#' When `"mcz"` is requested, only the thresholds FreeSurfer ships simulation
#' tables for are accepted (equivalent values are separated by `/`):
#'   \itemize{
#'   \item 13 / 1.3 / 0.05,
#'   \item 20 / 2.0 / 0.01,
#'   \item 23 / 2.3 / 0.005,
#'   \item 30 / 3.0 / 0.001, \* default
#'   \item 33 / 3.3 / 0.0005,
#'   \item 40 / 4.0 / 0.0001.
#' }
#' For `"rft"` alone, any value between 10 and 50 is accepted, since the
#' threshold is passed straight to `mri_surfcluster --thmin`.
#' @param cwp_thr Numeric value for the cluster-wise p-value threshold (on top of
#'  all corrections). Must be between 0 and `0.05`, the conventional maximum.
#'  Use `0.025` when both hemispheres are analyzed (a Bonferroni correction for
#'  the two tests) and `0.05` for a single hemisphere; anything stricter is
#'  valid too. Setting it to `0` reports every cluster, unpruned.
#'  Default: `0.025`.
#' @param save_optional_cluster_info Logical indicating whether to save additional
#'  output form `mri_surfcluster` call. See [compute_clusters()]
#'  for details. Default: `FALSE`.
#' @param save_ss Logical indicating whether to save the super-subject matrix
#'  ("ss") as an .rds file that can be then re-used in future analyses. This can
#'  also be a character string specifying the directory where ss should be saved.
#'  When `TRUE`, the ss matrix will be saved in `<outp_dir>/ss` by
#'  default. Default: `FALSE`.
#' @param save_residuals Logical indicating whether to save the residuals.mgh
#'   file. Default: `FALSE`.
#' @param save_cov Character vector of two fixed effect term names or `NULL`.
#'   When specified, the covariance between the two terms is extracted and saved
#'   for later analysis (e.g. simple slopes).
#' @param verbose Logical indicating whether to display progress messages.
#'   Default: `TRUE`.
#'
#' @details
#' \strong{Supported Brain Surface Metrics:}
#' The outcome specified in `formula` should be a brain surface metric
#' among:
#' \itemize{
#'   \item `vw_thickness` - Cortical thickness
#'   \item `vw_area` - Cortical surface area (white  surface)
#'   \item `vw_area.pial` - Cortical surface area (pial surface)
#'   \item `vw_curv` - Mean curvature
#'   \item `vw_jacobian_white` - Jacobian determinant (white surface)
#'   \item `vw_pial` - Pial surface coordinates
#'   \item `vw_pial_lgi` - Local gyrification index (pial surface)
#'   \item `vw_sulc` - Sulcal depth
#'   \item `vw_volume` - Gray matter volume
#'   \item `vw_w_g.pct` - White/gray matter intensity ratio
#'   \item `vw_white.H` - Mean curvature (white surface)
#'   \item `vw_white.K` - Gaussian curvature (white surface)
#' }
#'
#' \strong{Statistical Approach:}
#' Because the design matrix \eqn{X} is identical at every vertex, the
#' (weighted) least squares solution is computed in closed form and the
#' expensive parts are pre-computed **once**:
#'
#' \deqn{\hat{\beta} = (X'WX)^{-1}X'WY}
#'
#' Here \eqn{Y} holds a whole *chunk* of vertices (one column per vertex), so
#' thousands of models are fitted with a handful of matrix products instead of
#' one `lm()` call per vertex. This is the same strategy used
#' by `QDECR::qdecr_fastlm` and it makes this function roughly two orders of
#' magnitude faster than [run_vw_lmm()].
#'
#' Note that, unlike [run_vw_lmm()], no vertex-wise model can fail to converge
#' here: the solution is exact. Vertices whose brain data contain non-finite
#' values are skipped and logged to the `.issues.log` file.
#'
#' \strong{Brain as exposure:}
#' The brain measure can also be a predictor, e.g.
#' `bmi ~ vw_thickness + age + sex`. The outcome is then a phenotype (the same
#' at every vertex) and the brain enters the design matrix, either as a main
#' effect or in interactions (`bmi ~ vw_thickness * sex + age`). It must enter
#' linearly: transformations such as `log(vw_thickness)` or
#' `poly(vw_thickness, 2)` are rejected.
#'
#' This is still solved in closed form. The covariates \eqn{Z} (all the terms
#' that do not involve the brain) are the same at every vertex, so they are
#' projected out **once**; by the Frisch-Waugh-Lovell theorem each vertex then
#' only needs the brain columns residualised on \eqn{Z}.
#' The results are identical to fitting `stats::lm()` at every vertex.
#' Vertices where the brain measure is constant, or collinear with the
#' covariates, cannot be estimated: they are skipped and logged to the
#' `.issues.log` file.
#'
#' A few things differ from the brain-as-outcome models:
#' \itemize{
#'   \item observations with a missing *outcome* are dropped (the brain data
#'     cannot be imputed, but the outcome and covariates can);
#'   \item the smoothness of the statistic maps, which the cluster-wise
#'     corrections need, is driven by the brain data rather than by the
#'     outcome. With a single brain term, the t-statistic of `vw_thickness` in
#'     `bmi ~ vw_thickness + Z` is *identical* to that of `bmi` in
#'     `vw_thickness ~ bmi + Z` (both are the same partial correlation), so the
#'     t-map is an ordinary brain-as-outcome map. Its smoothness is that of the
#'     brain measure residualised on the covariates, which is what is
#'     estimated (and what `resid` holds, and `save_residuals` saves). This is
#'     exact under the null hypothesis and slightly conservative otherwise.
#'     With brain interactions the two models are no longer equivalent and
#'     this is a reasonable approximation;
#'   \item measurement error in the brain measure attenuates its coefficient
#'     towards zero (regression dilution), unlike measurement error in an
#'     outcome;
#'   \item `mtc = "tfce"` can only correct the brain term, in a model without
#'     brain interactions.
#' }
#'
#' \strong{Weights:}
#' With `weights`, the estimates are weighted least squares, which for inverse
#' probability or sampling weights are the survey-weighted (pseudo-likelihood)
#' estimates. The default model-based standard errors, however, assume that the
#' weights are precision weights (\eqn{Var(\varepsilon_i) = \sigma^2 / w_i});
#' for sampling weights they are wrong, and `se_type = "robust"` should be used
#' (Solon, Haider & Wooldridge, 2015). With repeated measures and
#' observation-level inverse probability of attrition weights, `se_type =
#' "robust", se_cluster = "<participant id>"` gives the weighted estimating
#' equations of Robins, Rotnitzky & Zhao (1995) with an independence working
#' correlation: for a linear model these estimate the same fixed effects as a
#' linear mixed model. The sandwich ignores that the weights were estimated,
#' which usually makes it slightly conservative. See the article "Weights,
#' selection and dropout" on the package website for when weighting is needed
#' at all, and which estimator fits which kind of weight.
#'
#' \strong{Weights and permutation:}
#' With `weights` and `mtc = "tfce"`, the residuals are permuted while the
#' weights stay with their rows. This is appropriate for sampling-type weights
#' (e.g. inverse probability weights), whose errors are exchangeable. For
#' precision weights (\eqn{Var(\varepsilon_i) = \sigma^2 / w_i}) the
#' residuals are not exchangeable, so the permutation null is approximate.
#'
#' \strong{Multiple Imputation:}
#' The function automatically detects and handles multiple imputed datasets
#' (created with `mice` or similar packages), pooling results according
#' to Rubin's rules. Fit statistics (e.g. AIC, R\eqn{^2}) and residuals are
#' averaged across imputed datasets. The averaged AIC is a descriptive
#' summary, not a formal model comparison: its penalty does not account for the
#' missing information. To compare a few candidate models formally, use pooled
#' Wald or likelihood-ratio tests (e.g. `mice::D1()`, `mice::D3()`) on a region
#' of interest or peak vertex.
#'
#' \strong{Parallel processing:}
#' Left and right cortical hemispheres are processed sequentially by default.
#' Parallel processing of the two hemispheres (and/or different metrics, models)
#' should be handled by the user (e.g., using SLURM job arrays or similar,
#' see vignette on parallelization).
#' Within each hemisphere, vertices are divided into chunks of size
#' `chunk_size` and processed in parallel across `n_cores` workers
#' (when `n_cores > 1`). When multiple imputed datasets are present,
#' these are processed sequentially within each chunk.
#'
#' Note that, on some systems, implicit parallelism in low-level matrix algebra
#' libraries (BLAS/LAPACK) can interfere with explicit parallelization. Since
#' this function is almost entirely matrix algebra, you may actually want to
#' leave BLAS threading **on** and set `n_cores = 1`, or disable the implicit
#' threading libraries before starting R and use `n_cores > 1`.
#' For example:
#' \preformatted{
#' export OPENBLAS_NUM_THREADS=1
#' export OMP_NUM_THREADS=1
#' export MKL_NUM_THREADS=1
#' export VECLIB_MAXIMUM_THREADS=1
#' export NUMEXPR_NUM_THREADS=1
#' }
#'
#' \strong{Output Files:}
#' Results are saved in FreeSurfer-compatible .mgh format for visualization
#' using `verywise` plotting functions ([plot_vw_map()],[plot_vw_diff()]...),
#' the [verywiseWIZard](https://github.com/SereDef/verywise-wizard),
#' FreeView or other neuroimaging software.
#'
#' @return A list of file-backed matrices ([bigstatsr::FBM] objects)
#' containing pooled coefficients, SEs, p-values, model fit statistics
#' (\eqn{R^2}, adjusted \eqn{R^2}, residual SD and AIC) and residuals (of the
#' brain measure: with the brain as exposure, these are the brain data
#' residualised on the covariates, see Details).
#' Each cluster-wise correction requested in `mtc` adds one further element of
#' cluster numbers: `mcz_clust` for `"mcz"` and `rft_clust` for `"rft"`.
#' Results are also automatically saved to disk in .mgh format.
#'
#' @note
#' \itemize{
#'   \item Ensure FreeSurfer is properly installed and the
#'     `FREESURFER_HOME` environment variable is set.
#'   \item Large datasets may require substantial memory. Consider adjusting
#'     `chunk_size` and `n_cores` based on your system specifications.
#' }
#'
#' @seealso `vignette("08-run-vw-lm", package = "verywise")`,
#' [run_vw_lmm()] for (multi-level) linear mixed models.
#'
#' @examples
#' \dontrun{
#' # Basic cortical thickness analysis
#' results <- run_vw_lm(
#'   formula = vw_thickness ~ age + sex + site,
#'   pheno = "path/to/phentype/data", # or data.frame object
#'   subj_dir = "/path/to/freesurfer/subjects",
#'   outp_dir = "/path/to/output",
#'   hemi = "lh",
#'   n_cores = 4)
#' }
#'
#' @template mtc-section
#'
#' @references
#' Robins, J.M., Rotnitzky, A. & Zhao, L.P. (1995). Analysis of semiparametric
#' regression models for repeated outcomes in the presence of missing data.
#' *Journal of the American Statistical Association*, 90(429), 106-121.
#' \doi{10.1080/01621459.1995.10476493}
#'
#' Solon, G., Haider, S.J. & Wooldridge, J.M. (2015). What are we weighting
#' for? *Journal of Human Resources*, 50(2), 301-316.
#' \doi{10.3368/jhr.50.2.301}
#'
#' @author Serena Defina, 2026.
#'
#' @importFrom foreach %dopar%
#'
#' @export
#'
run_vw_lm <- function(
  # Basic settings
  formula,
  pheno,
  subj_dir,
  outp_dir = NULL,
  # Brain data processing
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  apply_cortical_mask = TRUE,
  folder_id = "folder_id",
  tolerate_surf_not_found = 20,
  # Modeling settings
  weights = NULL,
  pvalue_method = c("t", "t-as-z"),
  se_type = c("model", "robust"),
  se_cluster = NULL,
  # Reproducibility and parallel processing
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  # Cluster estimation
  mtc = 'mcz',
  tfce_control = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  fwhm = 10,
  mcz_thr = 30,
  cwp_thr = 0.025,
  # Output control
  save_optional_cluster_info = FALSE,
  save_ss = FALSE,
  save_residuals = FALSE,
  save_cov = NULL,
  verbose = TRUE
) {
  vw_init_message('Linear model', verbose = verbose)

  hemi <- match.arg(hemi)
  pvalue_method <- match.arg(pvalue_method)
  se_type <- match.arg(se_type)

  measure <- check_formula(formula, allow_exposure = TRUE)
  # Is the brain the outcome (`vw_thickness ~ age`) or the exposure
  # (`bmi ~ vw_thickness + age`)?
  role <- get_brain_role(formula)
  brain_is_exposure <- role$role == "exposure"

  model_desc <- if (brain_is_exposure) {
    paste(deparse(formula, width.cutoff = 500L), collapse = ' ')
  } else {
    paste(as.character(formula)[c(1, 3)], collapse = ' ') # Only rhs
  }

  if (!is.null(reformulas::findbars(formula))) {
    vw_error(c(
      "x" = "`formula` contains random-effect terms: {.val2 {model_desc}}",
      ">" = "Use {.fn run_vw_lmm} for (multi-level) mixed models."
    ))
  }

  if (brain_is_exposure) {
    vw_message(
      '* Exposure: {.val2 {get_outcome_name(hemi, measure)}}',
      verbose = verbose
    )
    vw_message('* Outcome:  {.val2 {role$outcome}}', verbose = verbose)
  } else {
    vw_message(
      '* Outcome: {.val2 {get_outcome_name(hemi, measure)}}',
      verbose = verbose
    )
  }
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)

  run <- start_pipeline(
    "run_vw_lm",
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = hemi,
    measure = measure,
    fs_template = fs_template,
    mtc = mtc,
    tfce_control = tfce_control,
    seed = seed,
    chunk_size = chunk_size,
    n_cores = n_cores,
    fwhm = fwhm,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    FS_HOME = FS_HOME,
    verbose = verbose
  )
  outp_dir <- run$outp_dir
  mtc <- run$mtc
  tfce_control <- run$tfce_control
  n_cores <- run$n_cores

  # Read phenotype data (if not already loaded) ================================
  data_list <- load_pheno(
    pheno,
    formula = formula,
    folder_id = folder_id,
    verbose = verbose
  )
  rm(pheno)

  data1 <- data_list[[1]]

  # Unpack model ===============================================================
  check_weights(weights, data1)
  check_se_type(se_type, se_cluster, data1, mtc = mtc)

  fixed_terms <- unpack_formula(formula, data1)

  # Check that the stacks are not overwritten by mistake and
  # save the stack names (i.e. fixed terms) to a lookup file
  write_stack_names(fixed_terms, outp_dir)

  folder_ids <- data1[, folder_id, drop = TRUE]

  cov_terms <- check_cov_spec(save_cov, fixed_terms)

  # Brain data =================================================================
  brain <- load_brain_data(
    data_list,
    folder_ids = folder_ids,
    subj_dir = run$subj_dir,
    ss_file = run$ss_file,
    outp_dir = outp_dir,
    save_ss = save_ss,
    measure = measure,
    hemi = hemi,
    fs_template = fs_template,
    n_cores = n_cores,
    fwhm = fwhm,
    tolerate_surf_not_found = tolerate_surf_not_found,
    apply_cortical_mask = apply_cortical_mask,
    chunk_size = chunk_size,
    verbose = verbose
  )
  ss <- brain$ss
  good_verts <- brain$good_verts
  chunk_seq <- brain$chunk_seq
  vw_n <- brain$n_verts
  data_list <- brain$data_list

  fe_n <- length(fixed_terms)
  n_obs <- nrow(data_list[[1]])
  m <- length(data_list)

  vw_message("Statistical model fitting", type = 'step', verbose = verbose)

  # Pre-compute the design matrix and its projections: for a single-level model
  # these are identical at every vertex, so the whole (weighted) least squares
  # solution reduces to a matrix product per chunk of vertices
  model_template <- precompile_lm(
    formula = formula,
    data_list = data_list,
    weights = weights,
    brain_role = role,
    se_type = se_type,
    se_cluster = se_cluster,
    verbose = verbose
  )

  # Rows of the phenotype / super-subject matrix actually used in the model
  keep_rows <- model_template$keep
  n_obs_effective <- model_template$n_obs

  check_template_terms(model_template$terms, fixed_terms)

  vw_message(
    c(
      "i" = "model includes {.val2 {fe_n}} parameters and
                      {.val2 {model_template$df}} residual degrees of freedom"
    ),
    verbose = verbose
  )

  # With the brain as exposure, the permutation null is only exact for the
  # brain term itself (see `make_perm_fun.vw_lm_predictor()`): check this now,
  # rather than after the whole fit
  if (brain_is_exposure && "tfce" %in% mtc) {
    brain_terms <- fixed_terms[model_template$brain_cols]
    if (model_template$q != 1L || !all(tfce_control$terms %in% brain_terms)) {
      vw_error(c(
        "x" = "With the brain as exposure, {.val tfce} can only correct the
               brain term, in a model without brain interactions.",
        "i" = "Requested: {.val {tfce_control$terms}}; brain term{?s}:
               {.val {brain_terms}}.",
        ">" = "Use {.val fdr}, {.val mcz} or {.val rft} for the other terms."
      ))
    }
  }

  weights_desc <- describe_weights(weights, model_template$w[[1]])

  if (se_type == "robust") {
    vw_message(
      c(
        "i" = if (is.null(se_cluster)) {
          "robust (HC1) standard errors"
        } else {
          "cluster-robust (CR1) standard errors, {.val2 {model_template$robust$n_clusters}}
           clusters ({.val2 {se_cluster}}), {.val2 {model_template$df_test}} degrees of
           freedom"
        }
      ),
      verbose = verbose
    )
  }

  if (!is.null(weights)) {
    vw_message(
      c("i" = "weighted least squares, weights: {.val2 {weights_desc}}"),
      verbose = verbose
    )
  }

  report_dropped_obs(n_obs, n_obs_effective, verbose = verbose)

  # Prepare FBM output =========================================================

  result_path <- file.path(outp_dir, paste(hemi, measure, sep = "."))

  # Fit statistics: r2, r2_adjusted, residual SD, aic
  out <- build_output_fbms(
    result_path,
    n_terms = fe_n,
    n_verts = vw_n,
    n_resid = n_obs_effective,
    n_fit_stats = length(LM_FIT_STATS),
    with_cov = !is.null(cov_terms),
    verbose = verbose
  )

  log_file <- paste0(result_path, ".issues.log") # Log model fitting issues

  # Parallel analyses ==========================================================
  progress_file <- paste0(result_path, ".progress.log")

  run_chunks(
    chunk_seq,
    label = "linear models",
    progress_file = progress_file,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose,
    chunk_fun = function(chunk) {
      # Solve all models in a chunk at once & pool over imputed datasets
      fit_chunk_closed_form(
        chunk,
        chunk_seq = chunk_seq,
        ss = ss,
        keep_rows = keep_rows,
        out = out,
        log_file = log_file,
        progress_file = progress_file,
        verbose = verbose,
        fit_fun = function(Y) {
          fit_chunk_lm(
            Y = Y,
            template = model_template,
            cov_eff = cov_terms,
            pvalue_method = pvalue_method
          )
        }
      )
    }
  )

  # Post-processing ============================================================
  vw_message("Post-processing", type = 'step', verbose = verbose)

  pval_trans <- get_pval_transforms(mtc)

  # Save model statistics into separate .mgh files
  result_bk <- convert_to_mgh(
    out,
    result_path,
    fixed_terms = fixed_terms,
    mfit_names = LM_FIT_STATS,
    stat_names = c(names(out), pval_trans), # do not save resid as mgh, leave as matrix
    save_resid = save_residuals,
    hemi = hemi,
    fs_template = fs_template,
    verbose = verbose
  )
  on.exit(remove_files(result_bk), add = TRUE)

  # Print the model fit summary before the (possibly slow) correction step, so
  # that the console output keeps reading "fit, then estimates"
  model_fit_summary <- summarize_lm_fit(fitstats = out$mfit, verbose = verbose)

  # Cluster-wise correction (using FreeSurfer) =================================
  # `mtc` may request several methods; each gets its own cluster container.
  # Note: this has to run before the residuals.mgh file is removed below, since
  # the smoothness estimation reads it.
  corrected <- correct_and_summarize(
    out = out,
    mtc = mtc,
    result_path = result_path,
    outp_dir = outp_dir,
    term_names = fixed_terms,
    hemi = hemi,
    fs_template = fs_template,
    n_verts = vw_n,
    good_verts = good_verts,
    FS_HOME = FS_HOME,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    save_optional_cluster_info = save_optional_cluster_info,
    verbose = verbose
  )

  out <- corrected$out

  on.exit(remove_files(corrected$files_to_remove), add = TRUE)

  # Threshold-free cluster enhancement ========================================
  # Unlike the cluster-wise methods, this needs the brain data again (to build
  # a permutation null), so it runs here rather than inside
  # `correct_and_summarize()`.
  tfce <- run_tfce(
    out = out,
    mtc = mtc,
    control = tfce_control,
    ss = ss,
    model_template = model_template,
    fixed_terms = fixed_terms,
    good_verts = good_verts,
    chunk_seq = chunk_seq,
    hemi = hemi,
    fs_template = fs_template,
    FS_HOME = FS_HOME,
    result_path = result_path,
    n_verts = vw_n,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose
  )
  out <- tfce$out

  finish_residuals(out, result_path, save_residuals, verbose = verbose)

  write_model_summary(
    paste0(result_path, ".model.summary.yml"),
    fields = list(
      model = model_desc,
      model_type = 'linear model',
      brain_role = role$role,
      outcome = if (brain_is_exposure) role$outcome else role$var,
      n_datasets = m,
      n_observations = n_obs,
      n_observations_effective = n_obs_effective,
      residual_df = as.integer(model_template$df),
      weights = weights_desc,
      standard_errors = if (se_type == "model") {
        "model-based"
      } else if (is.null(se_cluster)) {
        "robust (HC1)"
      } else {
        paste0(
          "cluster-robust (CR1), clusters: ",
          se_cluster,
          " (",
          model_template$robust$n_clusters,
          "), test df: ",
          model_template$df_test
        )
      },
      n_vertices = as.integer(count_vertices(fs_template)),
      n_vertices_effective = length(good_verts),
      pvalue_method = pvalue_method,
      # What was actually applied, which can differ from what was asked
      # for when a cluster method had no simulation table available
      multiple_testing_correction = corrected$mtc,
      model_fit = model_fit_summary,
      results = corrected$results,
      cluster_correction = corrected$cluster_correction,
      tfce_correction = tfce$info,
      tfce_results = tfce$results,
      covariance_between_terms = paste(cov_terms, collapse = 'and')
    ),
    seed = seed,
    start_time = run$start_time
  )

  vw_message("Done! :)", type = 'step', verbose = verbose)

  return(out)
}
