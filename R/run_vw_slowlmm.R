# =============================================================================
# run_vw_slowlmm(): vertex-wise linear mixed models with lme4, fitting each
# vertex from scratch (no model template).
#
# Exported:
#   run_vw_slowlmm()
# =============================================================================

#' @title Run vertex-wise linear mixed model using [lme4::lmer()] (without refitting)
#'
#' @description
#' This is an alternative to the main function for conducting vertex-wise
#' linear mixed model analyses on brain surface metrics.
#' This is almost identical to [run_vw_lmm()] but it estimates a linear
#' mixed model from scratch at each vertex with [lme4::lmer()] (instead of
#' refitting from a template).
#'
#' Both functions fit the *same* model, with the same estimand and
#' interpretation: [run_vw_lmm()] also re-estimates the variance components
#' and fixed effects at every vertex, it only starts the optimiser from the
#' variance parameters of a template fit, rather than from lme4's default
#' starting values. Results can only differ where the likelihood is flat or
#' has several optima (near-singular fits, complex random-effect structures),
#' and a difference between the two is itself a sign that the fit at that
#' vertex is ill-conditioned. `run_vw_slowlmm()` is then the reference, but it
#' is slower. Use it to check a subset of vertices (e.g. an ROI), or when the
#' random-effect structure is complex.
#'
#' @param formula A model formula object. This should specify a linear mixed
#'   model \code{lme4} syntax. The outcome variable should be one of the
#'   supported brain surface metrics (see Details). Example:
#'   \code{vw_thickness ~ age * sex + site + (1|participant_id)}.
#' @param pheno Either a \code{data.frame}/\code{tibble} containing the
#'   "phenotype" data (i.e., already loaded in the global environment), or a
#'   string specifying the file path to phenotype data. Supported file formats:
#'   .rds, .csv, .txt, .sav (SPSS).
#'   The data should be in \strong{long} format and it should contain all the
#'   variables specified in the left-hand side of the \code{formula} (i.e., after the `~`)
#'   plus the \code{folder_id} column.
#' @param subj_dir Character string specifying the path to FreeSurfer data
#'   directory. Must follow the verywise directory structure (see package
#'   vignette for details).
#' @param outp_dir Character string specifying the output directory for results.
#'   If \code{NULL} (default), creates a "verywise_results" sub-directory in the
#'   current working directory (not recommended).
#' @param hemi Character string specifying which hemisphere to analyze.
#'   Options: `"lh"` (left hemisphere: default), `"rh"` (right hemisphere).
#' @param fs_template Character string specifying the FreeSurfer template for
#'   vertex registration. Options:
#'   \itemize{
#'   \item \code{"fsaverage"} (default) = 163842 vertices (highest resolution),
#'   \item \code{"fsaverage6"} = 40962 vertices,
#'   \item \code{"fsaverage5"} = 10242 vertices,
#'   \item \code{"fsaverage4"} = 2562 vertices,
#'   \item \code{"fsaverage3"} = 642 vertices
#'   }
#'   Note that lower resolutions should be only used to downsample the brain
#'   map, for faster model tuning. The final analyses should also run using
#'   \code{fs_template = "fsaverage"} to avoid (small) imprecisions in vertex
#'   registration and smoothing.
#' @param apply_cortical_mask Logical indicating whether to exclude non-cortical
#'   vertices from analysis. Default: \code{TRUE} (recommended).
#' @param folder_id Character string specifying the column name in \code{pheno}
#'   that contains subject directory names of the input neuroimaging data
#'   (e.g. "sub-001_ses-baseline" or "site1/sub-010_ses-F1"). These are expected
#'   to be nested inside \code{subj_dir}.
#'   Default: \code{"folder_id"}.
#' @param tolerate_surf_not_found Integer indicating how many brain surface
#'   files listed in \code{folder_id} can be missing from \code{subj_dir}. If
#'   the number of missing or corrupted files is
#'   \code{ > tolerate_surf_not_found } execution will stop.
#'   Default: \code{20L}.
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
#' @param verbose Logical indicating whether to display progress messages.
#'   Default: `TRUE`.
#'
#' @details
#' See [run_vw_lmm()] for details.
#'
#' @template mtc-section
#'
#' @author Serena Defina, 2026.
#'
#' @importFrom foreach %dopar%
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
#' @export
#'
run_vw_slowlmm <- function(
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
    "run_vw_slowlmm",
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

  random_groups <- vapply(
    reformulas::findbars(formula),
    \(x) deparse(x[[3]]),
    character(1)
  )

  vw_message(
    c(
      "i" = "model includes {.val2 {fe_n}} fixed and {.val2 {length(random_groups)}} random parameters."
    ),
    verbose = verbose
  )

  # Estimate the model from scratch at each vertex (no model template)
  fit_fun <- function(y) {
    lapply(
      data_list,
      fit_lmm,
      y = y,
      y_name = paste0("vw_", measure),
      model_formula = formula,
      REML = REML,
      lmm_control = lmm_control,
      weights = weights
    )
  }

  # Fit the first vertex once, to learn how many observations the model
  # actually uses (rows with missing data are dropped by `lmer`)
  probe <- fit_fun(ss[, good_verts[1]])

  n_obs_effective <- unique(lengths(lapply(probe, `[[`, "resid")))

  if (length(n_obs_effective) != 1L) {
    vw_error('Missing pattern is inconsistent across imputations.')
  }

  # No fitted template here, so only the source of the weights is reported
  weights_desc <- describe_weights(weights)

  if (!is.null(weights)) {
    vw_message(
      c("i" = "weighted model, weights: {.val2 {weights_desc}}"),
      verbose = verbose
    )
  }

  # Prepare FBM output =========================================================

  result_path <- file.path(outp_dir, paste(hemi, measure, sep = "."))

  # Fit statistics: singular_fits, aic, r2_conditional, r2_marginal, icc by group
  out <- build_output_fbms(
    result_path,
    n_terms = fe_n,
    n_verts = vw_n,
    n_resid = n_obs_effective,
    n_fit_stats = (4L + length(random_groups)),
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
    random_terms = random_groups,
    stat_names = c(names(out), pval_trans),
    save_resid = save_residuals,
    hemi = hemi,
    fs_template = fs_template,
    verbose = verbose
  )
  on.exit(remove_files(result_bk), add = TRUE)

  # Print summary (before the, possibly slow, correction step)
  model_fit_summary <- summarize_lmm_fit(
    fitstats = out$mfit,
    random_terms = random_groups,
    verbose = verbose
  )

  # Cluster-wise correction (using FreeSurfer) =================================
  # `mtc` may request several methods; each gets its own cluster container.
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
      n_groups = as.list(random_groups),
      residual_df = as.integer(probe[[1]]$df_resid),
      REML = REML,
      weights = weights_desc,
      n_vertices = as.integer(count_vertices(fs_template)),
      n_vertices_effective = length(good_verts),
      model_fit = model_fit_summary,
      # What was actually applied, which can differ from what was asked
      # for when a cluster method had no simulation table available
      multiple_testing_correction = corrected$mtc,
      results = corrected$results,
      cluster_correction = corrected$cluster_correction
    ),
    pipeline = "run_vw_slowlmm",
    seed = seed,
    start_time = run$start_time
  )

  vw_message("Done! :)", type = 'step', verbose = verbose)

  return(out)
}
