# =============================================================================
# run_vw_lmm(): vertex-wise linear mixed models with lme4, updating a
# precompiled model template at each vertex.
#
# Exported:
#   run_vw_lmm()
# =============================================================================

#' @title Run vertex-wise linear mixed model using [lme4::lmer()]
#'
#' @description
#' This is the main function for conducting vertex-wise linear mixed model
#' analyses on brain surface metrics. It will first check use inputs, prepare
#' the phenotype data(list) and the brain (outcome) data, then it will fit a
#' linear mixed model at each vertex of the specified hemisphere (updating a
#' model compiled once with [lme4::lmer()]), extract key statistics and
#' perform multiple testing correction.
#'
#' The function supports analysis of both single and multiple imputed datasets.
#' It also automatically handles cortical masking, and provides several
#' multiple testing strategies: vertex-wise FDR, and cluster-wise correction
#' using either FreeSurfer's Monte Carlo simulations or Gaussian random field
#' theory. Several can be combined in a single run, see the `mtc` argument.
#'
#' @param formula A model formula object. This should specify a linear mixed
#'   model `lme4` syntax. The outcome variable should be one of the
#'   supported brain surface metrics (see Details). Example:
#'   `vw_thickness ~ age * sex + site + (1|participant_id)`.
#' @param pheno Either a `data.frame`/`tibble` containing the
#'   "phenotype" data (i.e., already loaded in the global environment), or a
#'   string specifying the file path to phenotype data. Supported file formats:
#'   .rds, .csv, .txt, .sav (SPSS).
#'   The data should be in **long** format and it should contain all the
#'   variables specified in the left-hand side of the `formula` (i.e., after the `~`)
#'   plus the `folder_id` column.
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
#' @param weights Optional string (the name of a column in the phenotype data)
#'   or numeric vector of observation weights, passed to [lme4::lmer()] as
#'   they are (not normalised). In lme4 these are **precision** weights: an
#'   observation with weight 2 has half the residual variance. They are not
#'   sampling or inverse-probability weights (IPW): with IPW, `lmer()` does not
#'   solve the weighted estimating equations, and estimates of between-subject
#'   effects stay biased. For IPW use [run_vw_fastlmm()] with participant-level
#'   weights; visit-level (dropout) weights are not supported (see the article
#'   on weights and missing data).
#'   Default: `NULL` (no weights).
#' @param lmm_control Optional list (of correct class, resulting from
#'   [lme4::lmerControl()] containing control parameters to be passed to
#'   [lme4::lmer()] (e.g. optimizer choice, convergence criteria,
#'   see the `?lmerControl` documentation for details.
#'   Default: `lme4::lmerControl(calc.derivs = FALSE)`, which skips the
#'   (slow) finite-difference gradient and Hessian computed after the optimiser
#'   has finished. This does not change the estimates or their standard errors
#'   (for linear mixed models these do not use the Hessian), and singular fits
#'   and non-zero optimiser return codes are still logged in `.issues.log`. What
#'   is lost are lme4's "failed to converge (max|grad|...)" and "nearly
#'   unidentifiable" warnings. These are often false positives at large sample
#'   sizes, but while tuning a model it is worth fitting a few vertices (or an
#'   ROI) with `lme4::lmerControl()` to check them.
#' @param REML Logical specifying whether to optimize the REML criterion (as opposed to
#'   the log-likelihood). Default: TRUE. Use `REML = FALSE` if you intend to do model
#'   comparison (using AIC output).
#' @param seed Integer specifying the random seed for reproducibility
#'   Default: 3108.
#' @param n_cores Integer specifying the number of CPU cores for parallel
#'   processing.
#'   Default: 1.
#' @param chunk_size Integer specifying the number of vertices processed per
#'   chunk in parallel operations. Larger values use more memory but may be
#'   faster.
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
#'   }
#'   Note that `"tfce"` is **not** available here: it needs a permutation null,
#'   which is only affordable in [run_vw_lm()]. See the section below, and
#'   `vignette("11-multiple-testing-correction")` for how to choose.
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
#'   (`<hemi>.<measure>.cov.mgh`, with the two terms recorded in the model
#'   summary), for later analysis: [vw_contrast()] uses it to test the
#'   difference between the two terms, and it is what simple slopes need.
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
#' The function uses [lme4::lmer()] for mixed-effects modeling, enabling
#' analysis of longitudinal and hierarchical data. The model is built once
#' and re-optimised at every vertex: variance components and fixed effects
#' are fully re-estimated each time, and all of `lmm_control` is honoured.
#' Fixed effects are tested with Wald t statistics on the residual degrees of
#' freedom of the model (`stats::df.residual()`, as `mice` does), combined into
#' the Barnard-Rubin degrees of freedom when imputed datasets are pooled. This
#' is not a Satterthwaite or Kenward-Roger correction, so p-values are somewhat
#' liberal in small samples (Luke, 2017). The smoothness used by the
#' cluster-wise correction is estimated from the *marginal* residuals,
#' \eqn{y - X\hat\beta}, see the multiple testing correction section.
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
#' The `verywise` package employs a carefully designed parallelization
#' strategy to maximize computational efficiency while avoiding the
#' performance penalties associated with nested parallelization.
#' Left and right cortical hemispheres are processed sequentially by default.
#' Parallel processing of the two hemispheres (and/or different metrics, models)
#' should be handled by the user (e.g., using SLURM job arrays or similar,
#' see vignette on parallelization).
#' Within each hemisphere, vertices are divided into chunks of size
#' `chunk_size` and processed in parallel across `n_cores` workers
#' (when `n_cores > 1`). When multiple imputed datasets are present,
#' these are processed sequentially within each vertex.
#'
#' Note that, on some systems, implicit parallelism in low-level matrix algebra
#' libraries (BLAS/LAPACK) can interfere with explicit parallelization. If you
#' feel like processing is taking too long, I recommend disabling these implicit
#' threading libraries before starting R.
#' For example:
#' \preformatted{
#' export OPENBLAS_NUM_THREADS=1
#' export OMP_NUM_THREADS=1
#' export MKL_NUM_THREADS=1
#' export VECLIB_MAXIMUM_THREADS=1
#' export NUMEXPR_NUM_THREADS=1
#' }
#'
#' Also note that using a very large number of cores (e.g. >120) may sometimes
#' cause worker initialization or other issues (e.g. R parallel processes
#' limits)
#'
#' \strong{Output Files:}
#' Results are saved in FreeSurfer-compatible .mgh format for visualization
#' using `verywise` plotting functions ([plot_vw_map()],[plot_vw_diff()]...),
#' the [verywiseWIZard](https://github.com/SereDef/verywise-wizard),
#' FreeView or other neuroimaging software.
#'
#' @return A named list of file-backed matrices ([bigstatsr::FBM] objects),
#'   also written to disk as `.mgh` maps:
#'   \describe{
#'     \item{`coef`, `se`, `p`}{Pooled estimates, standard errors and p-values,
#'       one row per fixed-effect term (`stack<i>` in the file names, see
#'       `stack_names.txt`).}
#'     \item{`mfit`}{Fit statistics, one row each, in this order: singular fit
#'       (0/1, `.singular.mgh`), AIC (`.aic.mgh`), conditional R\eqn{^2}
#'       (`.r2c.mgh`), marginal R\eqn{^2} (`.r2m.mgh`), then one ICC per
#'       random-effect term (`.icc1.mgh`, ...). Averaged across imputed
#'       datasets.}
#'     \item{`resid`}{Marginal residuals \eqn{y - X\hat\beta}, one row per
#'       observation (averaged across imputed datasets), used to estimate the
#'       smoothness.}
#'   }
#'   plus the results of the requested multiple testing correction(s) (e.g.
#'   `mcz_clust`).
#'
#' @note
#' \itemize{
#'   \item Ensure FreeSurfer is properly installed and the
#'     `FREESURFER_HOME` environment variable is set.
#'   \item Large datasets may require substantial memory. Consider adjusting
#'     `chunk_size` and `n_cores` based on your system specifications.
#'   \item For reproducibility, always specify a `seed`.
#' }
#'
#' @seealso [run_vw_slowlmm()], which builds the model from scratch at every
#' vertex, [run_vw_fastlmm()] for a closed-form random-intercept model, and
#' `vignette("03-run-vw-lmm", package = "verywise")` for detailed
#' usage examples.
#'
#' @examples
#' \dontrun{
#' # Basic cortical thickness analysis
#' results <- run_vw_lmm(
#'   formula = vw_thickness ~ age + sex + site + (1|participant_id),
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
#' Luke, S.G. (2017). Evaluating significance in linear mixed-effects models in
#' R. *Behavior Research Methods*, 49(4), 1494-1502.
#' \doi{10.3758/s13428-016-0809-y}
#'
#' Barnard, J. & Rubin, D.B. (1999). Small-sample degrees of freedom with
#' multiple imputation. *Biometrika*, 86(4), 948-955.
#' \doi{10.1093/biomet/86.4.948}
#'
#' @author Serena Defina, 2024.
#'
#' @importFrom foreach %dopar%
#'
#' @export
#'
run_vw_lmm <- function(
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
  lmm_control = lme4::lmerControl(calc.derivs = FALSE),
  REML = TRUE,
  # Reproducibility and parallel processing
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  # Cluster estimation
  mtc = 'mcz',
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
  vw_init_message('Linear mixed model', verbose = verbose)

  hemi <- match.arg(hemi)
  measure <- check_formula(formula)
  check_random_effects(formula)
  model_desc <- paste(as.character(formula)[c(1, 3)], collapse = ' ') # Only lhs

  vw_message(
    '* Outcome: {.val2 {get_outcome_name(hemi, measure)}}',
    verbose = verbose
  )
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)

  run <- start_pipeline(
    "run_vw_lmm",
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = hemi,
    measure = measure,
    fs_template = fs_template,
    mtc = mtc,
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

  # Number of fixed terms, observations and (imputed) datasets
  fe_n <- length(fixed_terms)
  n_obs <- nrow(data_list[[1]])
  m <- length(data_list)

  vw_message("Statistical model fitting", type = 'step', verbose = verbose)

  # Build the model once: `refit_lmm()` only re-optimises it at each vertex,
  # which avoids repeated parsing and model construction
  model_template <- precompile_lmm(
    formula = formula,
    data_list = data_list,
    tmp_y = ss[, good_verts[1]],
    measure = measure,
    weights = weights,
    lmm_control = lmm_control,
    REML = REML,
    verbose = verbose
  )

  tpl <- describe_lmm_template(model_template)
  n_random_groups <- tpl$n_groups
  n_obs_effective <- tpl$n_obs_effective

  weights_desc <- describe_weights(weights, stats::weights(model_template[[1]]))

  if (!is.null(weights)) {
    vw_message(
      c("i" = "weighted model, weights: {.val2 {weights_desc}}"),
      verbose = verbose
    )
  }

  vw_message(
    c(
      "i" = "model includes {.val2 {fe_n}} fixed parameters and {.val2 {n_random_groups}} groups"
    ),
    verbose = verbose
  )

  # Loop through imputed datasets and refit the cached template at each vertex
  refitters <- Map(
    make_lmm_refitter,
    model_template,
    attr(model_template, "lf"),
    MoreArgs = list(lmm_control = lmm_control)
  )
  fit_fun <- function(y) {
    lapply(refitters, refit_lmm, y = y, cov_eff = cov_terms)
  }

  # Prepare FBM output =========================================================

  result_path <- file.path(outp_dir, paste(hemi, measure, sep = "."))

  # Fit statistics: singular_fits, aic, r2_conditional, r2_marginal, icc by group
  out <- build_output_fbms(
    result_path,
    n_terms = fe_n,
    n_verts = vw_n,
    n_resid = n_obs_effective,
    n_fit_stats = (4L + length(n_random_groups)),
    with_cov = !is.null(cov_terms),
    verbose = verbose
  )

  log_file <- paste0(result_path, ".issues.log") # Log model fitting issues

  # Parallel analyses ==========================================================
  progress_file <- paste0(result_path, ".progress.log")

  run_chunks(
    chunk_seq,
    label = "linear mixed models",
    progress_file = progress_file,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose,
    chunk_fun = function(chunk) {
      fit_chunk_lmer(
        chunk = chunk,
        chunk_seq = chunk_seq,
        brain_data = ss,
        fit_fun = fit_fun,
        fbms = out,
        m = m,
        n_terms = fe_n,
        cov_eff = cov_terms,
        log_file = log_file,
        progress_file = progress_file,
        verbose = verbose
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
    random_terms = names(n_random_groups),
    stat_names = c(names(out), pval_trans), # do not save resid as mgh, leave as matrix
    save_resid = save_residuals,
    hemi = hemi,
    fs_template = fs_template,
    verbose = verbose
  )
  on.exit(remove_files(result_bk), add = TRUE)

  # Print summary (before the, possibly slow, correction step)
  model_fit_summary <- summarize_lmm_fit(
    fitstats = out$mfit,
    random_terms = names(n_random_groups),
    verbose = verbose
  )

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

  finish_residuals(out, result_path, save_residuals, verbose = verbose)

  write_model_summary(
    paste0(result_path, ".model.summary.yml"),
    fields = list(
      model = model_desc,
      n_datasets = m,
      n_observations = n_obs,
      n_observations_effective = n_obs_effective,
      n_groups = as.list(n_random_groups),
      # The same rows at every vertex, so the template's
      residual_df = as.integer(stats::df.residual(model_template[[1]])),
      REML = REML,
      weights = weights_desc,
      n_vertices = as.integer(count_vertices(fs_template)),
      n_vertices_effective = length(good_verts),
      model_fit = model_fit_summary,
      # What was actually applied, which can differ from what was asked
      # for when a cluster method had no simulation table available
      multiple_testing_correction = corrected$mtc,
      results = corrected$results,
      cluster_correction = corrected$cluster_correction,
      covariance_between_terms = fixed_terms[cov_terms]
    ),
    pipeline = "run_vw_lmm",
    seed = seed,
    start_time = run$start_time
  )

  vw_message("Done! :)", type = 'step', verbose = verbose)

  return(out)
}
