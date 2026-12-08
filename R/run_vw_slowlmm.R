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
#' mixed model from scratch at each vertex (instead of refitting from a template)
#' This is done using the [fit_lmm()] function. 
#'
#' Use this pipeline when you have reason to believe that the random effect 
#' structure is very different across vertices. In all test I have run so far, 
#' `run_vw_lmm()` and `run_vw_slowlmm()` give identical fixed term results.  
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
#' @param weights Optional string or numeric vector of weights for the linear mixed model.
#'   You can use this argument to specify inverse-probability weights. If this
#'   is a string, the function look for a column with that name in the phenotype
#'   data. Note that these are not normalized or standardized in any way.
#'   Default: \code{NULL} (no weights).
#' @param lmm_control Optional list (of correct class, resulting from
#'   \code{lmerControl()} containing control parameters to be passed to
#'   \code{lme4::lmer()} (e.g. optimizer choice, convergence criteria,
#'   see the \code{?lmerControl} documentation for details.
#'   Default: (uses default settings).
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
#'   \item `"rft"` = Gaussian random field theory cluster correction. Same
#'     cluster-level family-wise control as `"mcz"`, but derived analytically
#'     from the estimated smoothness, so it needs no simulation tables and
#'     works at **any** `fs_template`.
#'   \item `"fdr"` = Benjamini-Hochberg false discovery rate. Controls the FDR
#'     at the **vertex** level.
#'   }
#'   Note that `"tfce"` is **not** available here: it needs a permutation null,
#'   which is only affordable in [run_vw_lm()]. See the section below, and
#'   `vignette("09-multiple-testing-correction")` for how to choose.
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
#' @inheritSection check_mtc Multiple testing correction
#'
#' @author Serena Defina, 2026.
#'
#' @importFrom foreach %dopar%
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
  lmm_control = lme4::lmerControl(calc.derivs=FALSE),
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
  verbose = TRUE) {
  
  vw_init_message('Linear mixed model', verbose = verbose)

  hemi <- match.arg(hemi)
  measure <- check_formula(formula)
  check_random_effects(formula)
  model_desc <- paste(as.character(formula)[c(1,3)], collapse = ' ') # Only lhs

  vw_message('* Outcome: {.val2 {get_outcome_name(hemi, measure)}}', verbose = verbose)
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)

  # Check user input ===========================================================
  vw_message("User input validation and set-up", type='step', verbose = verbose)

  # Path specifications
  if (verbose) cli::cli_progress_step('Input and output paths', spinner=TRUE)
  
  subj_dir <- ensure_dir(subj_dir)
  outp_dir <- ensure_dir(outp_dir, create_if_not = TRUE)

  ss_file <- check_ss_exists(subj_dir, hemi, measure, fs_template)

  # Numeric input
  if (verbose) cli::cli_progress_step('Check settings and prepare environment', spinner=TRUE)

  mtc <- check_mtc(mtc, call_fn = "run_vw_slowlmm")

  n_cores <- check_common_args(seed = seed, chunk_size = chunk_size,
    n_cores = n_cores, mtc = mtc, fwhm = fwhm, mcz_thr = mcz_thr,
    cwp_thr = cwp_thr, FS_HOME = FS_HOME, verbose = verbose)

  if (verbose) cli::cli_progress_done()

  old_opts <- prepare_session(seed)
  on.exit(options(old_opts), add = TRUE)

  start.time <- Sys.time()

  # Read phenotype data (if not already loaded) ================================

  data_list <- load_pheno(pheno, formula = formula, folder_id = folder_id,
                             verbose = verbose)
  rm(pheno)

  # Extract first dataset
  data1 <- data_list[[1]]

  # Unpack model ===============================================================
  check_weights(weights, data1)

  fixed_terms <- unpack_formula(formula, data1)

  # Check that the stacks are not overwritten by mistake and
  # Save the stack names (i.e. fixed terms) to a lookup file
  write_stack_names(fixed_terms, outp_dir)

  folder_ids <- data1[, folder_id, drop=TRUE] # ensure this is always a character vector 

  # Read and clean vertex data =================================================
  
  vw_message("Brain data processing", type='step', verbose = verbose)
  
  ss_loc <- resolve_ss_dir(save_ss, outp_dir)
  if (!ss_loc$save) on.exit(unlink(ss_loc$dir, recursive = TRUE), add = TRUE)

  ss <- get_supersubject(
    subj_dir = subj_dir,
    ss_file = ss_file,
    folder_ids = folder_ids,
    ss_dir = ss_loc$dir,
    save_ss = ss_loc$save,
    measure = measure,
    hemi = hemi,
    fs_template = fs_template,
    n_cores = n_cores,
    fwhm = fwhm,
    tolerate_surf_not_found = tolerate_surf_not_found,
    verbose = verbose)

  # Select the vertices to analyze and split them into chunks ==================
  verts <- select_vertices(ss, hemi = hemi, fs_template = fs_template,
    apply_cortical_mask = apply_cortical_mask, chunk_size = chunk_size,
    verbose = verbose)

  good_verts <- verts$good_verts
  chunk_seq <- verts$chunk_seq
  # Number of vertices
  vw_n <- verts$n_verts

  # Ensure phenotype and ss row order matches ==================================
  data_list <- match_rows(ss_file = ss$bk, pheno = data_list,
                               folder_ids = folder_ids)

  data1 <- data_list[[1]]

  # Number of terms (excluding random terms)
  fe_n <- length(fixed_terms)
  # Number of participants*timepoint (long format)
  n_obs <- nrow(data1)
  # Number of (imputed) datasets
  m <- length(data_list)

  vw_message(c(">" = "Ready to run {.val {length(good_verts)}} models
                     (split in {.val2 {length(chunk_seq)}} chunks)."),
             verbose = verbose)

  vw_message("Statistical model fitting", type='step', verbose = verbose)
  
  random_groups <- sapply(reformulas::findbars(formula), function(x) deparse(x[[3]]))

  vw_message(c("i"= "model includes {.val2 {fe_n}} fixed and {.val2 {length(random_groups)}} random parameters."),
    verbose = verbose)

  # Estimate the model from scratch at each vertex (no model template)
  fit_fun <- function(y) lapply(data_list, fit_lmm,
                                y = y,
                                y_name = paste0("vw_", measure),
                                model_formula = formula,
                                REML = REML,
                                lmm_control = lmm_control,
                                weights = weights)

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
    vw_message(c("i" = "weighted model, weights: {.val2 {weights_desc}}"),
      verbose = verbose)
  }

  # Prepare FBM output =========================================================

  result_path <- file.path(outp_dir, paste(hemi, measure, sep = "."))

  # Fit statistics: singular_fits, aic, r2_conditional, r2_marginal, icc by group
  out <- build_output_fbms(result_path, n_terms = fe_n, n_verts = vw_n,
    n_resid = n_obs_effective, n_fit_stats = (4L + length(random_groups)),
    verbose = verbose)

  log_file <- paste0(result_path, ".issues.log") # Log model fitting issues

  # Parallel analyses ==========================================================

  progress_file <- paste0(result_path, ".progress.log")
  on.exit(if (file.exists(progress_file)) file.remove(progress_file), add = TRUE)

  # Progress bar setup # note progressr only works with doFuture not doParallel
  if (verbose) {
    cli::cli_progress_step("Fitting linear mixed models... this may take some time", spinner=TRUE)
    vw_message(c("i"="Check the {.file {basename(progress_file)}} file for updates."))
  }
  with_parallel(n_cores = n_cores,
    seed = seed,
    verbose = verbose,
    expr = {
      foreach::foreach(chunk = chunk_seq,
        .packages = c("bigstatsr"),
        .export = c("fit_chunk_lmer", "fit_lmm", "pool_vertex", "pool_chunk",
                    "init_progress_tracker", "update_progress_tracker")
    ) %dopar% { # Only parallel if n_cores > 1

      fit_chunk_lmer(chunk = chunk, chunk_seq = chunk_seq, brain_data = ss,
        fit_fun = fit_fun,
        fbms = out, m = m, n_terms = fe_n,
        log_file = log_file, progress_file = progress_file, verbose = verbose)
    }
  })

  if (verbose) cli::cli_progress_done()

  # Post-processing ============================================================
  vw_message("Post-processing", type='step', verbose = verbose)

  pval_trans <- get_pval_transforms(mtc)

  # Save model statistics into separate .mgh files
  result_bk <- convert_to_mgh(out, result_path,
                 fixed_terms = fixed_terms,
                 random_terms = random_groups,
                 stat_names = c(names(out), pval_trans),
                 verbose = verbose)
  on.exit(remove_files(result_bk), add = TRUE)

  resid_mgh_path <- paste(result_path, "residuals.mgh", sep = ".")
  if (!save_residuals) on.exit(file.remove(resid_mgh_path), add = TRUE)

  # Print summary (before the, possibly slow, correction step)
  model_fit_summary <- summarize_lmm_fit(fitstats = out$mfit,
    random_terms = random_groups, verbose = verbose)

  # Cluster-wise correction (using FreeSurfer) =================================
  # `mtc` may request several methods; each gets its own cluster container.
  corrected <- correct_and_summarize(out = out,
    mtc = mtc,
    result_path = result_path,
    outp_dir = outp_dir,
    term_names = fixed_terms,
    stack_paths = paste0(result_path, ".stack", seq_along(fixed_terms)),
    hemi = hemi,
    fs_template = fs_template,
    n_verts = vw_n,
    good_verts = good_verts,
    FS_HOME = FS_HOME,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    save_optional_cluster_info = save_optional_cluster_info,
    mask = paste0(result_path, ".finalMask.mgh"),
    verbose = verbose)

  out <- corrected$out

  on.exit(remove_files(corrected$files_to_remove), add = TRUE)

  end.time <- Sys.time()

  yaml::write_yaml(
    list(
      'model'=model_desc,
      'n_datasets'=m,
      'n_observations'=n_obs,
      'n_observations_effective'=n_obs_effective,
      'n_groups'=as.list(random_groups),
      'weights'=weights_desc,
      'n_vertices'=as.integer(count_vertices(fs_template)),
      'n_vertices_effective'=length(good_verts),
      'model_fit' = model_fit_summary,
      # What was actually applied, which can differ from what was asked
      # for when a cluster method had no simulation table available
      'multiple_testing_correction'= corrected$mtc,
      'results'= corrected$results,
      'cluster_correction' = corrected$cluster_correction,
      'random_seed' = as.integer(seed),
      'date'=as.character(Sys.Date()),
      'computation_time_min'=difftime(end.time, start.time, units = "mins"),
      'verywise_version'=as.character(utils::packageVersion('verywise'))),
    file=paste0(result_path, ".model.summary.yml"), column.major = FALSE)

  vw_message("Done! :)", type='step', verbose = verbose)

  return(out)
}
