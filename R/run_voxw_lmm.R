# =============================================================================
# run_voxw_lmm(): voxel-wise linear mixed models with lme4 (experimental).
#
# Exported:
#   run_voxw_lmm()
# =============================================================================

#' @title
#' Run voxel-wise linear mixed model using \code{lme4::lmer()}
#'
#' @description
#' This is is the main function for conducting voxel-wise linear mixed model
#' analyses on brain morphology. It will first check use inputs, prepare
#' the phenotype data(list) and fit a linear mixed model with [lme4::lmer()]
#' at each voxel.
#'
#' The function supports analysis of both single and multiple imputed datasets.
#' --TODO-- It also automatically handles roi masking.
#'
#' Multiple testing correction here is **false discovery rate only, and not
#' configurable**: unlike the surface pipelines there is no `mtc` argument. The
#' cluster-wise methods rely on FreeSurfer's surface tools (`mris_fwhm` and
#' `mri_surfcluster`), which do not apply to volumes, and threshold-free cluster
#' enhancement would need voxel (rather than vertex) adjacency. See the section
#' below for what the other pipelines offer.
#'
#' @param formula A model formula object. This should specify a linear mixed
#'   model \code{lme4} syntax. The outcome variable should be one of the
#'   supported brain surface metrics (see Details). Example:
#'   \code{vw_value ~ age * sex + site + (1|participant_id)}.
#' @param pheno Either a \code{data.frame}/\code{tibble} containing the
#'   "phenotype" data (i.e., already loaded in the global environment), or a
#'   string specifying the file path to phenotype data. Supported file formats:
#'   .rds, .csv, .txt, .sav (SPSS).
#'   The data should be in \strong{long} format and it should contain all the
#'   variables specified in the left-hand side of the \code{formula} (i.e., after the `~`)
#'   --TODO: no checking done so far-- plus the \code{obs_id} column.
#' @param ss_file A path to the super-subject matrix file (observations by voxels). The
#'   rows are assumed in the same order as the phenotype. .csv formats are currently
#'   supported.
#' @param outp_dir Character string specifying the output directory for results.
#'   If \code{NULL} (default), creates a "results" sub-directory in the
#'   current working directory (not recommended).
#' @param brain_template Integer (required): the number of voxels, i.e. the
#'   number of columns of `ss_file` to analyse. Volumetric data have no
#'   FreeSurfer surface template, hence this is not called `fs_template` as in
#'   the vertex-wise pipelines.
#' @param apply_mask Optional logical vector with one element per voxel
#'   (i.e. of length `brain_template`): only voxels marked `TRUE` are analysed.
#'   Default: `NULL` (analyse all voxels). Unlike `apply_cortical_mask` in the
#'   vertex-wise pipelines (a switch for the FreeSurfer cortex mask), this is the
#'   mask itself.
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
#' @param save_residuals Logical indicating whether to keep the residual matrix
#'   (as a [bigstatsr::FBM] backing file in `outp_dir`). Default: \code{FALSE}.
#' @param verbose Logical indicating whether to display progress messages.
#'   Default: \code{TRUE}.
#'
#' \strong{Statistical Approach:}
#' The function uses \code{lme4::lmer()} for mixed-effects modeling, enabling
#' analysis of longitudinal and hierarchical data. Fixed effects are tested
#' with Wald t statistics on the residual degrees of freedom of the model
#' (Barnard-Rubin degrees of freedom when imputed datasets are pooled), and
#' corrected for multiple testing with the Benjamini-Hochberg false discovery
#' rate (written to the `*.fdr.mgh` maps).
#'
#' \strong{Multiple Imputation:}
#' The function automatically detects and handles multiple imputed datasets
#' (created with \code{mice} or similar packages), pooling results according
#' to Rubin's rules. Fit statistics (e.g. AIC, R\eqn{^2}) and residuals are
#' averaged across imputed datasets. The averaged AIC is a descriptive
#' summary, not a formal model comparison: its penalty does not account for the
#' missing information. To compare a few candidate models formally, use pooled
#' Wald or likelihood-ratio tests (e.g. `mice::D1()`, `mice::D3()`) on a region
#' of interest or peak vertex.
#'
#' \strong{Parallel processing:}
#' The \code{verywise} package employs a carefully designed parallelization
#' strategy to maximize computational efficiency while avoiding the
#' performance penalties associated with nested parallelization.
#' Parallel processing of multiple models should be handled by the user
#' (e.g., using SLURM job arrays or similar, see vignette on parallelisation).
#' Within a single run_voxw_lmm call, voxels are divided into chunks of size
#' \code{chunk_size} and processed in parallel across \code{n_cores} workers
#' (when \code{n_cores > 1}). When multiple imputed datasets are present,
#' these are processed sequentially within each voxel.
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
#' Results are saved in --TODO-- format for visualization
#' with --TODO--
#'
#' @return A named list of file-backed matrices ([bigstatsr::FBM] objects),
#'   also written to disk as `.mgh` volumes:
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
#'   The FDR-corrected p-values are written as `.fdr.mgh` volumes.
#'
#' @note
#' \itemize{
#'   \item Large datasets may require substantial memory. Consider adjusting
#'     \code{chunk_size} and \code{n_cores} based on your system specifications.
#'   \item For reproducibility, always specify a \code{seed}.
#' }
#'
#' @seealso [run_vw_lmm()], its vertex-wise counterpart.
#'
#'
#' @template mtc-section
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
run_voxw_lmm <- function(
  # Basic settings
  formula,
  pheno,
  ss_file,
  outp_dir = NULL,
  # Brain data processing
  brain_template = NULL,
  apply_mask = NULL,
  # Modeling settings
  weights = NULL,
  lmm_control = lme4::lmerControl(calc.derivs = FALSE),
  REML = TRUE,
  # Reproducibility and parallel processing
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  # Cluster estimation TODO
  # Output control
  save_residuals = FALSE,
  verbose = TRUE
) {
  vw_init_message('Linear mixed model', verbose = verbose)

  require_packages('bigreadr', call_fn = 'run_voxw_lmm')

  measure <- check_formula(formula, measure_control = FALSE)
  check_random_effects(formula)
  model_desc <- paste(as.character(formula)[c(1, 3)], collapse = ' ') # Only lhs

  vw_message('* Outcome: {.val2 voxel values ({measure})}', verbose = verbose)
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)

  # Check user input ===========================================================
  vw_message(
    "User input validation and set-up",
    type = 'step',
    verbose = verbose
  )

  if (verbose) {
    cli::cli_progress_step(
      'Check settings and prepare environment',
      spinner = TRUE
    )
  }

  outp_dir <- ensure_dir(outp_dir, create_if_not = TRUE)

  check_numeric_param(brain_template, integer = TRUE, lower = 1)

  check_numeric_param(seed, integer = TRUE, lower = 0)
  check_numeric_param(chunk_size, integer = TRUE, lower = 1, upper = 5000) # for memory safety

  n_cores <- check_cores(n_cores)

  # Other set-up stuff =========================================================

  old_opts <- prepare_session(seed)
  on.exit(options(old_opts), add = TRUE)

  start.time <- Sys.time()

  # Read phenotype data (if not already loaded) ================================

  # Note: `folder_id = NULL` because this pipeline does not read FreeSurfer
  # subject directories (the brain data comes from a single matrix file)
  data_list <- load_pheno(
    pheno,
    formula = formula,
    folder_id = NULL,
    verbose = verbose
  )
  rm(pheno)

  # Extract first dataset
  data1 <- data_list[[1]]

  check_weights(weights, data1)

  fixed_terms <- unpack_formula(formula, data1)

  # Read and clean vertex data =================================================

  vw_message("Brain data processing", type = 'step', verbose = verbose)
  vw_message(
    "* reading super-subject file from {.path {ss_file}}",
    verbose = verbose
  )

  ss <- bigstatsr::big_read(
    ss_file,
    type = 'float',
    select = 1:brain_template,
    backingfile = file.path(outp_dir, "ss")
  )

  on.exit(unlink(file.path(outp_dir, "ss.bk")), add = TRUE)

  if (verbose) {
    cli::cli_progress_step(
      'Clean and chunk super-subject matrix',
      spinner = TRUE
    )
  }

  vw_message(
    c(
      "!" = "Note that the brain data values are not checked in this pipeline."
    ),
    verbose = verbose
  )
  good_voxels <- seq_len(brain_template)
  if (!is.null(apply_mask)) {
    if (!is.logical(apply_mask) || length(apply_mask) != brain_template) {
      vw_error(c(
        "{.arg apply_mask} must be a logical vector of length
                  {.val {brain_template}} (one element per voxel).",
        "x" = "You supplied a {.cls {class(apply_mask)}} of length
                        {.val {length(apply_mask)}}."
      ))
    }
    good_voxels <- which(apply_mask & !is.na(apply_mask))
  }

  # Ensure phenotype and ss row order matches ==================================
  vw_message(
    c(
      "!" = "Note that the match between rows in the phenotype vs. brain data is not checked in this pipeline."
    ),
    verbose = verbose
  )

  data1 <- data_list[[1]]

  # Prepare chunk sequence =====================================================
  chunk_seq <- make_chunk_sequence(good_voxels, chunk_size = chunk_size)

  # Number of voxels (output maps cover all of them, masked ones stay NA)
  vw_n <- brain_template
  # Number of terms (excluding random terms)
  fe_n <- length(fixed_terms)
  # Number of participants*timepoint (long format)
  n_obs <- nrow(data1)
  # Number of (imputed) datasets
  m <- length(data_list)

  if (verbose) {
    cli::cli_progress_done()
  }

  vw_message(
    c(
      ">" = "Ready to run {.val {length(good_voxels)}} models 
                     (split in {.val2 {length(chunk_seq)}} chunks)."
    ),
    verbose = verbose
  )

  vw_message("Statistical model fitting", type = 'step', verbose = verbose)

  # Build the model once: `refit_lmm()` only re-optimises it at each vertex,
  # which avoids repeated parsing and model construction
  model_template <- precompile_lmm(
    formula = formula,
    data_list = data_list,
    tmp_y = ss[, 1],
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

  # Prepare FBM output =========================================================

  result_path <- file.path(outp_dir, measure)

  # Fit statistics: singular_fits, aic, r2_conditional, r2_marginal, icc by group
  out <- build_output_fbms(
    result_path,
    n_terms = fe_n,
    n_verts = vw_n,
    n_resid = n_obs_effective,
    n_fit_stats = (4L + length(n_random_groups)),
    verbose = verbose
  )

  log_file <- paste0(result_path, ".issues.log") # Log model fitting issues

  # Parallel analyses ==========================================================

  progress_file <- paste0(result_path, ".progress.log")

  # Loop through imputed datasets and refit the cached template at each voxel
  refitters <- Map(
    make_lmm_refitter,
    model_template,
    attr(model_template, "lf"),
    MoreArgs = list(lmm_control = lmm_control)
  )
  fit_fun <- function(y) {
    lapply(refitters, refit_lmm, y = y, cov_eff = NULL)
  }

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
        log_file = log_file,
        progress_file = progress_file,
        verbose = verbose
      )
    }
  )

  # Post-processing ==========================================================
  vw_message("Post-processing", type = 'step', verbose = verbose)

  # Save model statistics into separate .mgh files
  result_bk <- convert_to_mgh(
    out,
    result_path,
    fixed_terms = fixed_terms,
    random_terms = names(n_random_groups),
    stat_names = c('coef', 'se', 'p', 'fdr', 'mfit'),
    verbose = verbose
  )
  on.exit(remove_files(result_bk), add = TRUE)

  # TODO: other multiple testing correction? =======================================
  model_fit_summary <- summarize_lmm_fit(
    fitstats = out$mfit,
    random_terms = names(n_random_groups),
    verbose = verbose
  )

  model_res_summary <- summarize_model_est(
    coef = out$coef,
    term_names = fixed_terms,
    verbose = verbose
  )

  if (save_residuals) {
    result_bk <- setdiff(result_bk, out$resid$backingfile)
    out$resid$save()
    vw_message(
      "Residual matrix saved to {.file {out$resid$rds}}",
      verbose = verbose,
      type = 'note'
    )
  } else {
    on.exit(remove_files(out$resid$backingfile), add = TRUE)
  }

  write_model_summary(
    paste0(result_path, ".model.summary.yml"),
    fields = list(
      model = model_desc,
      n_datasets = m,
      n_observations = n_obs,
      n_observations_effective = n_obs_effective,
      n_groups = as.list(n_random_groups),
      REML = REML,
      weights = weights_desc,
      n_voxels = brain_template,
      n_voxels_effective = length(good_voxels),
      model_fit = model_fit_summary,
      results = model_res_summary
    ),
    pipeline = "run_voxw_lmm",
    seed = seed,
    start_time = start.time
  )

  vw_message("Done! :)", type = 'step', verbose = verbose)

  return(out)
}
