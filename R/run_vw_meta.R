# =============================================================================
# run_vw_meta(): vertex-wise random-effects meta-analysis of results from
# several studies (metafor).
#
# Exported:
#   run_vw_meta()
# =============================================================================

#' @title
#' Vertex-wise Random-Effects Meta-Analysis Across Studies
#'
#' @description
#' This function runs a vertex-wise random-effects meta-analysis across multiple
#' studies (sites or cohorts). Is expects individual study results as they are
#' outputted but `verywise::run_vw_lmm` or by `QDECR`.
#'
#' @param term Character. Name of the model term to visualize (matches entries in `stack_names.txt`).
#' @param hemi Character string specifying which hemisphere to analyze.
#'   Options: `"lh"` (left hemisphere: default), `"rh"` (right hemisphere).
#' @param measure Character. Surface measure, e.g. `'area'`, `'thickness'`, `'volume'`. Defaults to `'area'`.
#' @param study_names Character vector of study names (must match the length of \code{res_dirs}).
#' @param study_weights Numeric vector of study weights (e.g. sample size)
#' @param meta_method Character. Controls meta-analysis method (see `metafor` method documentation). 
#'    Default: "REML" (random-effect meta-analysis), common alternatives are "FE" (fixed effect meta-analysis)
#' @param meta_pvalue Character. Controls p-value estimation. Default: "knha" for Knapp-Hartung or 
#'    Hartung-Knapp-Sidik-Jonkman method (that accounts for low number of studies). 
#' @param res_dirs Character vector. Path to the directories containing vertex-wise result files (`*.mgh`) of each study.
#' @param outp_dir Character string specifying the output directory for results.
#'   If \code{NULL} (default), creates a "verywise_results" sub-directory in the
#'   current working directory (not recommended).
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
#' @param seed Integer specifying the random seed for reproducibility
#'   Default: 3108.
#' @param n_cores Integer specifying the number of CPU cores for parallel
#'   processing.
#'   Default: 1.
#' @param chunk_size Integer specifying the number of vertices processed per
#'   chunk in parallel operations. Larger values use more memory but may be
#'   faster.
#'   Default: 1000.
#' @param FS_HOME Character string specifying the FreeSurfer home directory.
#'   Defaults to \code{FREESURFER_HOME} environment variable.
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
#'  output form \code{mri_surfcluster} call. See \code{\link{compute_clusters}}
#'  for details. Default: \code{FALSE}.
#' @param verbose Logical. verbose execution (default: TRUE)
#'
#' @return A named list with three \code{FBM} objects:
#'   \describe{
#'     \item{coef}{Meta-analytic effect size estimates at each vertex.}
#'     \item{se}{Meta-analytic standard errors at each vertex.}
#'     \item{p}{Meta-analytic p-values at each vertex.}
#'   }
#'   Additionally, these are exported as MGH files in the working directory.
#'
#' @details
#' For each vertex, the function loads the effect size and standard error from each study, computes the variance,
#' and runs a random-effects meta-analysis using \code{\link[metafor]{rma}}. Results are saved as
#' Filebacked Big Matrices (FBM) and as MGH files for downstream neuroimaging analysis.
#'
#' @seealso \code{\link[metafor]{rma}}, \code{\link[bigstatsr]{FBM}}
#'
#' @examplesIf dir.exists("study1/results")
#' run_vw_meta(
#'   term = "age",
#'   hemi = "lh",
#'   measure = "area",
#'   study_names = c("Study1", "Study2"),
#'   res_dirs = c("study1/results", "study2/results")
#' )
#'
#' @inheritSection check_mtc Multiple testing correction
#'
#' @export
run_vw_meta <- function(term, 
                        hemi = c('lh','rh'),
                        measure = "area",
                        study_names, 
                        study_weights = NULL,
                        meta_method = "REML",
                        meta_pvalue = "knha",
                        res_dirs,
                        outp_dir = NULL,
                        mtc = 'mcz',
                        fs_template = 'fsaverage',
                        # Reproducibility and parallel processing
                        seed = 3108,
                        n_cores = 1,
                        chunk_size = 1000,
                        # Cluster estimation
                        FS_HOME = Sys.getenv("FREESURFER_HOME"),
                        mcz_thr = 30,
                        cwp_thr = 0.025,
                        save_optional_cluster_info = FALSE,
                        verbose = TRUE) {
  
  vw_init_message('Meta-analysis', verbose = verbose)
  
  # Validate input
  hemi <- match.arg(hemi)
  check_measure(measure)
  n_studies <- length(study_names)

  vw_message('* Outcome: {.val2 {get_outcome_name(hemi, measure)}}', verbose = verbose)
  vw_message('* Predictor: {.val2 {term}}', verbose = verbose)
  vw_message('* {.strong {n_studies}} studies: {study_names}', verbose = verbose)
  vw_message(' ', verbose = verbose)

  if (verbose) cli::cli_progress_step('User input validation and set-up', spinner=TRUE)
  
  require_packages('metafor', call_fn = 'run_vw_meta')

  outp_dir <- ensure_dir(outp_dir, create_if_not = TRUE)
  
  if (length(res_dirs) != n_studies) {
    vw_error('The number of result directories ({length(res_dirs)}) does not match the number of studies ({n_studies}).')
  }

  if (!is.null(study_weights) & length(study_weights) != n_studies) {
    vw_error('The number of weights provided ({length(study_weights)}) does not match the number of studies ({n_studies}).')
  }

  if (length(term) == 1) term <- rep(term, n_studies) else if (length(term) != n_studies) {
    vw_error("The number of terms ({length(term)}) must be 1 or match the number of studies ({n_studies}).")
  }

  stack_paths <- vapply(seq_len(n_studies), function(s) {
  
    res_dir <- ensure_dir(res_dirs[s])
    s_term <- term[s]
    
    # Find term stack index
    stack_file <- file.path(res_dir, "stack_names.txt")
    
    if (!file.exists(stack_file)) {
      vw_error("Cannot find `stack_names.txt` in {.file {res_dir}}")
    }
    
    stack_ids <- utils::read.table(stack_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    
    if (!s_term %in% stack_ids$stack_name) {
      vw_error("Term {.warn {s_term}} not found in {.file {res_dir}/stack_names.txt}")
    }

    s_stack <- paste0('stack', stack_ids[stack_ids$stack_name == s_term, 'stack_number'])
    
    # Return the constructed file path to vapply
    file.path(res_dir, paste(hemi, measure, s_stack, sep = '.'))
    
  }, FUN.VALUE = character(1), USE.NAMES = FALSE)

  mtc <- check_mtc(mtc, call_fn = "run_vw_meta")

  # Note: `fwhm` is not validated here, it is read from the input studies below
  n_cores <- check_common_args(seed = seed, chunk_size = chunk_size,
    n_cores = n_cores, mtc = mtc, fwhm = NULL, mcz_thr = mcz_thr,
    cwp_thr = cwp_thr, FS_HOME = FS_HOME, verbose = verbose)

  # There are no residuals to estimate the smoothness from here, so any
  # cluster-wise correction uses the average smoothness of the input studies
  fwhm <- NULL
  fwhms <- NULL

  if (any(MTC_CLUSTER_METHODS %in% mtc)) {

    fwhms <- vapply(res_dirs, function(s) {
      as.numeric(readLines(file.path(s, paste(hemi, measure, 'fwhm.dat', sep='.'))))
    }, FUN.VALUE = numeric(1), USE.NAMES = FALSE)

    fwhm <- mean(fwhms)

    vw_message(c("i"="Average smoothness = {.val {fwhm}}", " "="input values {fwhms}"))
  }

  # Cortical mask
  is_cortex <- mask_cortex(hemi = hemi, fs_template = fs_template)

  n_verts <- length(is_cortex)

  if (verbose) cli::cli_progress_done()

  old_opts <- prepare_session(seed)
  on.exit(options(old_opts), add = TRUE)

  if (verbose) cli::cli_progress_step('Load study estimates', spinner=TRUE)
  
  # Temporary output matrices
  result_path <- file.path(outp_dir, paste(hemi, measure, term[1], sep = "."))
  
  # Effect sizes
  ef_vw <- build_output_fbm(result_path, "stud.coef", nrow = n_studies, ncol = n_verts, 
    verbose = verbose)
  # Variance of effect sizes
  se_vw <- build_output_fbm(result_path, "stud.se", nrow = n_studies, ncol = n_verts)
  
  on.exit(file.remove(
    paste(result_path, 'stud', c('coef', 'se'), 'bk', sep='.')), add = TRUE)

  for (s in seq_len(n_studies)) {
    res_path <- stack_paths[s]
    ef_vw[s, ] <- load_mgh(paste0(res_path, ".coef.mgh"))
    se_vw[s, ] <- load_mgh(paste0(res_path, ".se.mgh"))
  }

  # Pooled coefficients, standard errors and p-values 
  c_vw <- build_output_fbm(result_path, "meta.coef", nrow = 1, ncol = n_verts)
  s_vw <- build_output_fbm(result_path, "meta.se", nrow = 1, ncol = n_verts)
  p_vw <- build_output_fbm(result_path, "meta.p", nrow = 1, ncol = n_verts)
  
  # Only process vertex where more than one study has estimate
  problem_verts <- flag_cols_with_na(ef_vw, n_cores = 1L, verbose = verbose)

  good_verts <- which(!problem_verts & is_cortex); rm(problem_verts)

  chunk_seq <- make_chunk_sequence(good_verts, chunk_size = chunk_size)

  vw_message(c(">" = "Ready to meta-analyze {.val {length(good_verts)}} vertices 
                     (split in {.val2 {length(chunk_seq)}} chunks)."),
             verbose = verbose)

  if (verbose) cli::cli_progress_step("Meta-analyzing results", spinner=TRUE)
  
  # Parallel analyses ==========================================================

  log_file <- paste0(result_path, ".issues.log") # Log model fitting issues

  progress_file <- paste0(result_path, ".progress.log")
  on.exit(if (file.exists(progress_file)) file.remove(progress_file), add = TRUE)

  if (verbose) {
    cli::cli_progress_step("Meta-analyzing results... check the {.file {basename(progress_file)}} file for updates.", 
    spinner=TRUE)
  }

  with_parallel(n_cores = n_cores, 
    seed = seed,
    verbose = verbose, 
    expr = {
      foreach::foreach(chunk = chunk_seq, 
        .packages = c("bigstatsr", "metafor"), 
        .export = c("init_progress_tracker", "update_progress_tracker")
    ) %dopar% { # Only parallel if n_cores > 1

      # Progress updates
      progress_tracker <- init_progress_tracker(chunk, chunk_seq, 
        progress_file = progress_file, verbose = verbose)

      for (v in chunk) {

        update_progress_tracker(v, progress_tracker,
          progress_file = progress_file, verbose = verbose)

        rma_args <- list(
          yi = ef_vw[, v], 
          sei = se_vw[, v], 
          method = meta_method, 
          test = meta_pvalue)

        # Only add weights to the argument list if they were provided
        if (!is.null(study_weights)) rma_args$weights <- study_weights

        meta_res <- tryCatch(
          do.call(metafor::rma, rma_args),
          error = function(e) {
            # log error
            cat(paste0(v, "\t", e, "\n"), file = log_file, append = TRUE)

            # return empty 
            list(beta = c(NA_real_), se = NA_real_, pval = NA_real_)
          }
        )
        
           c_vw[, v] <- meta_res$beta[1]
           s_vw[, v] <- meta_res$se
           p_vw[, v] <- meta_res$pval
        }
      }
  })

  if (verbose) cli::cli_progress_done()

  out <- list(coef = c_vw, se = s_vw, p = p_vw)

  # Post-processing ============================================================
  vw_message("Post-processing", type='step', verbose = verbose)

  # Save model statistics into separate .mgh files
  pval_trans <- get_pval_transforms(mtc)
  
  # NOTE: `fixed_terms = NULL` on purpose. A meta-analysis estimates exactly one
  # term, and `result_path` already names it (e.g. `lh.area.age`), so the maps
  # are written as `lh.area.age.coef.mgh` without a redundant `.stack1` infix.
  # The cluster-wise correction below reads `<result_path>.-log10p.mgh`, so the
  # two have to agree.
  result_bk <- convert_to_mgh(out, result_path,
                 fixed_terms = NULL,
                 random_terms = NULL,
                 stat_names = c("coef", "se", "p", pval_trans),
                 verbose = verbose)
  on.exit(remove_files(result_bk), add = TRUE)

  # Cluster-wise correction (using FreeSurfer) =================================
  # `mtc` may request several methods; each gets its own cluster container.
  # Note: unlike the other pipelines, there are no residuals to estimate the
  # smoothness from, so `fwhm` is the average of the input studies (computed
  # above) and passed in rather than estimated here.
  corrected <- correct_and_summarize(out = out,
    mtc = mtc,
    result_path = result_path,
    outp_dir = outp_dir,
    term_names = term[1],
    stack_paths = result_path,
    hemi = hemi,
    fs_template = fs_template,
    n_verts = n_verts,
    fwhm = fwhm,
    FS_HOME = FS_HOME,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    save_optional_cluster_info = save_optional_cluster_info,
    mask = NULL,
    # The cluster backing files are a deliverable here, so they are kept
    remove_clust_bk = FALSE,
    remove_masks = FALSE,
    extra_info = list('input_fwhms' = fwhms),
    fs_verbose = TRUE,
    verbose = verbose)

  out <- corrected$out

  on.exit(remove_files(corrected$files_to_remove), add = TRUE)

  yaml::write_yaml(
    list(
      'n_studies'=n_studies,
      'study_weights'=study_weights,
      'n_vertices'=n_verts,
      'n_vertices_effective'=length(good_verts),
      # What was actually applied, which can differ from what was asked
      # for when a cluster method had no simulation table available
      'multiple_testing_correction'= corrected$mtc,
      'results'= corrected$results,
      'cluster_correction' = corrected$cluster_correction,
      'meta_method'=meta_method,
      'meta_pvalue'=meta_pvalue,
      'random_seed' = as.integer(seed),
      'date'=as.character(Sys.Date()),
      'metafor_version'=as.character(utils::packageVersion('metafor')),
      'verywise_version'=as.character(utils::packageVersion('verywise'))),
    file=paste0(result_path, ".meta.summary.yml"), column.major = FALSE)


  vw_message("Done! :)", type='step', verbose = verbose)

  return(out)
}
