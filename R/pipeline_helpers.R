# =============================================================================
# Shared building blocks of the `run_vw_*` / `run_voxw_*` pipelines.
#
# Every analysis pipeline in `verywise` follows the same skeleton:
#
#   validate input -> load phenotype -> get brain data -> select vertices ->
#   create output containers -> fit models in parallel chunks -> post-process
#
# Only the "fit models" step really differs between pipelines, so the other
# steps live here and are shared, rather than copied into each `run_*` function.
# =============================================================================


#' @title Prepare the R session for a vertex-wise analysis
#'
#' @description
#' Silences the `bigstatsr` float downcast warning and sets a parallel-safe RNG
#' (`"L'Ecuyer-CMRG"`) with the requested seed.
#'
#' @param seed Integer random seed.
#'
#' @returns Invisibly, the previous `options()` values, so that the caller can
#'   restore them with `on.exit(options(old_opts), add = TRUE)`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_prepare_session <- function(seed) {

  # Avoid bigstatsr warning about lost precision (float vs. double)
  old_opts <- options(bigstatsr.downcast.warning = FALSE)

  # Ensure reproducible seeds in parallel settings
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)

  invisible(old_opts)
}


#' @title Validate the settings shared by all vertex-wise pipelines
#'
#' @description
#' Checks the numeric parameters that every `run_*` function accepts and, when
#' Monte Carlo cluster correction is requested, the FreeSurfer set-up.
#'
#' @param seed Integer random seed.
#' @param chunk_size Number of vertices processed per chunk.
#' @param n_cores Number of CPU cores requested.
#' @param mtc Multiple testing correction strategy, already resolved with
#'   [match.arg()] by the caller.
#' @param fwhm Smoothing kernel full-width half-maximum, or `NULL` to skip the
#'   check (e.g. in [run_vw_meta()], where it is read from the input studies).
#' @param mcz_thr,cwp_thr Monte Carlo and cluster-wise p-value thresholds.
#' @param FS_HOME FreeSurfer home directory.
#' @param verbose Logical.
#'
#' @returns The (possibly reduced) number of cores to use, see `check_cores()`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_validate_common <- function(seed, chunk_size, n_cores,
                               mtc = "fdr",
                               fwhm = NULL,
                               mcz_thr = 30,
                               cwp_thr = 0.025,
                               FS_HOME = Sys.getenv("FREESURFER_HOME"),
                               verbose = TRUE) {

  check_numeric_param(seed, integer = TRUE, lower = 0)
  check_numeric_param(chunk_size, integer = TRUE, lower = 1, upper = 5000) # for memory safety

  if (identical(mtc, "mcz")) {
    if (!is.null(fwhm)) check_numeric_param(fwhm, lower = 1, upper = 30)
    check_numeric_param(mcz_thr, set = c(13, 20, 23, 30, 33, 40))
    check_numeric_param(cwp_thr, set = c(0.025, 0.05))
    check_freesurfer_setup(FS_HOME, verbose = verbose)
  }

  check_cores(n_cores)
}


#' @title Load the phenotype data and transform it into a list of data.frames
#'
#' @description
#' Reads the phenotype from file (when `pheno` is a path), normalizes single
#' and multiply imputed inputs into a `list` of `data.frame`s (see
#' [imp2list()]) and validates it against the model formula.
#'
#' @param pheno A `data.frame`, a (list of) imputed dataset(s), or a file path.
#' @param formula The model formula.
#' @param folder_id Name of the column holding the subject directory names, or
#'   `NULL` to skip the `check_data_list()` validation (used by pipelines that
#'   do not read FreeSurfer directories).
#' @param verbose Logical.
#'
#' @returns A `list` of `data.frame`s.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_load_pheno <- function(pheno, formula, folder_id = "folder_id", verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Load and transform phenotype', spinner = TRUE)

  if (is.character(pheno)) pheno <- load_pheno_file(pheno)

  # Transform to list of dataframes (imputed and single datasets alike)
  data_list <- imp2list(pheno)

  # Check that the data_list is not empty, it contains data.frames of the same
  # dims, and that `folder_id` and all variables specified in the formula are
  # present in the data
  if (!is.null(folder_id)) check_data_list(data_list, folder_id, formula)

  if (verbose) cli::cli_progress_done()

  data1 <- data_list[[1]]

  vw_message(" * Phenotype: {.val {length(data_list)}} dataset{?s} of dimensions
             {.val2 { nrow(data1) }} x {.val2 { ncol(data1) }}.", verbose = verbose)

  data_list
}


#' @title Resolve where the super-subject matrix should live
#'
#' @description
#' Implements the `save_ss` argument of the `run_*` functions: `TRUE` keeps the
#' matrix in `<outp_dir>/ss`, a character string is treated as a (created if
#' needed) directory, and `FALSE` keeps it in `<outp_dir>/ss` only for the
#' duration of the analysis.
#'
#' @param save_ss Logical or character, see [run_vw_lmm()].
#' @param outp_dir Output directory of the analysis.
#'
#' @returns A `list` with the `dir` to use and a logical `save` telling the
#'   caller whether the directory should be kept (if not, the caller is
#'   responsible for deleting it on exit).
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_resolve_ss_dir <- function(save_ss, outp_dir) {

  if (is.character(save_ss)) {
    list(dir = check_path(save_ss, create_if_not = TRUE), save = TRUE)
  } else {
    list(dir = file.path(outp_dir, 'ss'), save = isTRUE(save_ss))
  }
}


#' @title Build (or re-use) the super-subject matrix
#'
#' @description
#' Dispatches to [build_supersubject()] when no super-subject file was found in
#' `subj_dir`, and to [subset_supersubject()] when one was (see
#' `check_ss_exists()`).
#'
#' @param subj_dir FreeSurfer (or super-subject) data directory.
#' @param ss_file Name of an existing super-subject `.rds` file, or `NULL`.
#' @param folder_ids Character vector of subject directory names.
#' @param ss_dir,save_ss Where to put the matrix and whether to keep it, see
#'   [vw_resolve_ss_dir()].
#' @param measure,hemi,fs_template Brain surface measure, hemisphere and
#'   template.
#' @param n_cores Number of CPU cores.
#' @param fwhm Smoothing kernel of the input surface files.
#' @param tolerate_surf_not_found Number of missing surface files tolerated.
#' @param verbose Logical.
#'
#' @returns A [bigstatsr::FBM] with one row per observation and one column per
#'   vertex.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_get_supersubject <- function(subj_dir, ss_file, folder_ids, ss_dir, save_ss,
                                measure, hemi, fs_template, n_cores, fwhm,
                                tolerate_surf_not_found, verbose = TRUE) {

  if (is.null(ss_file)) {

    build_supersubject(
      subj_dir = subj_dir,
      folder_ids = folder_ids,
      supsubj_dir = ss_dir,
      measure = measure,
      hemi = hemi,
      fs_template = fs_template,
      n_cores = n_cores,
      fwhmc = paste0("fwhm", fwhm),
      save_rds = save_ss,
      error_cutoff = tolerate_surf_not_found,
      verbose = verbose)

  } else {

    subset_supersubject(
      supsubj_dir = subj_dir,
      supsubj_file = ss_file,
      folder_ids = folder_ids,
      new_supsubj_dir = ss_dir,
      fs_template = fs_template,
      n_cores = n_cores,
      save_rds = save_ss,
      error_cutoff = tolerate_surf_not_found,
      verbose = verbose)
  }
}


#' @title Select the vertices to analyze and split them into chunks
#'
#' @description
#' Combines the cortical mask (see [mask_cortex()]) with a check for vertices
#' that contain 0 values (see [fbm_col_has_0()]), then splits the surviving
#' vertices into chunks for (parallel) processing.
#'
#' @param ss The super-subject [bigstatsr::FBM].
#' @param hemi,fs_template Hemisphere and FreeSurfer template.
#' @param apply_cortical_mask Logical, whether to exclude non-cortical vertices.
#' @param chunk_size Number of vertices per chunk.
#' @param verbose Logical.
#'
#' @returns A `list` with the `good_verts` indices, the `chunk_seq` list of
#'   chunks (see [make_chunk_sequence()]) and the total number of vertices
#'   `n_verts` in the template.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_select_vertices <- function(ss, hemi, fs_template,
                               apply_cortical_mask = TRUE,
                               chunk_size = 1000,
                               verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Clean and chunk super-subject matrix', spinner = TRUE)

  # Cortical mask
  is_cortex <- if (apply_cortical_mask) {
    mask_cortex(hemi = hemi, fs_template = fs_template)
  } else {
    rep(TRUE, as.integer(count_vertices(fs_template)))
  }

  # Additionally check that there are no vertices that contain any 0s
  problem_verts <- fbm_col_has_0(ss, n_cores = 1L, verbose = verbose)

  good_verts <- which(!problem_verts & is_cortex)

  if (verbose) cli::cli_progress_done()

  list(good_verts = good_verts,
       chunk_seq = make_chunk_sequence(good_verts, chunk_size = chunk_size),
       n_verts = length(is_cortex))
}


#' @title Create the file-backed containers for the model results
#'
#' @description
#' One [bigstatsr::FBM] per statistic, all with one column per vertex. The
#' names (and order) of the returned list are the `stat_names` understood by
#' [convert_to_mgh()].
#'
#' @param result_path Base path of the output files.
#' @param n_terms Number of (fixed effect) model terms.
#' @param n_verts Number of vertices in the template.
#' @param n_resid Number of residuals per vertex (i.e. observations used).
#' @param n_fit_stats Number of model fit statistics stored per vertex.
#' @param with_cov Logical, whether to also create a covariance container.
#' @param verbose Logical.
#'
#' @returns A named `list` of [bigstatsr::FBM] objects: `coef`, `se`, `p`,
#'   `mfit`, `resid` and (optionally) `cov`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_build_output_fbms <- function(result_path, n_terms, n_verts, n_resid,
                                 n_fit_stats, with_cov = FALSE, verbose = FALSE) {

  # Note: default single precision (32 bits)
  fbms <- list(
    # Coefficients, SE and P-values
    coef = build_output_fbm(result_path, "coef", nrow = n_terms, ncol = n_verts,
                            verbose = verbose),
    se   = build_output_fbm(result_path, "se",   nrow = n_terms, ncol = n_verts),
    p    = build_output_fbm(result_path, "p",    nrow = n_terms, ncol = n_verts),
    # Fit statistics
    mfit = build_output_fbm(result_path, "mfit", nrow = n_fit_stats, ncol = n_verts),
    # Residuals
    resid = build_output_fbm(result_path, "resid", nrow = n_resid, ncol = n_verts)
  )

  # Covariance between two terms
  if (with_cov) {
    fbms$cov <- build_output_fbm(result_path, "cov", nrow = 1, ncol = n_verts)
  }

  fbms
}


#' @title Fit one chunk of vertices, one model at a time
#'
#' @description
#' The inner loop shared by the "one model per vertex" pipelines
#' ([run_vw_lmm()], [run_vw_lmm2()] and [run_voxw_lmm()]): for every vertex in
#' `chunk` it extracts the brain data, fits the model(s) through `fit_fun`,
#' pools the results across imputed datasets with [vw_pool()], logs any errors
#' or warnings and writes the statistics into their file-backed containers.
#'
#' Vertices whose model failed are logged and skipped, so they keep the initial
#' values of the output containers (`NA` for estimates, 1 for p-values).
#'
#' @param chunk Integer vector of vertex indices, an element of `chunk_seq`.
#' @param chunk_seq The full list of chunks, see [make_chunk_sequence()].
#' @param brain_data An [bigstatsr::FBM] with one column per vertex.
#' @param fit_fun A function of a single argument (the vertex data) returning a
#'   list of per-dataset model outputs, i.e. the `out_stats` input of
#'   [vw_pool()].
#' @param fbms The output containers, see [vw_build_output_fbms()].
#' @param m Number of (imputed) datasets.
#' @param n_terms Number of (fixed effect) model terms.
#' @param cov_eff Optional pair of term indices whose covariance is extracted.
#' @param log_file Path of the file collecting model fitting issues.
#' @param progress_file Path of the file collecting progress updates.
#' @param verbose Logical.
#'
#' @returns `NULL`, invisibly. Called for its side effects on `fbms`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_fit_chunk <- function(chunk, chunk_seq, brain_data, fit_fun, fbms,
                         m, n_terms, cov_eff = NULL,
                         log_file, progress_file, verbose = TRUE) {

  # Progress updates
  progress_tracker <- init_progress_tracker(chunk, chunk_seq,
    progress_file = progress_file, verbose = verbose)

  for (v in chunk) {

    update_progress_tracker(v, progress_tracker,
      progress_file = progress_file, verbose = verbose)

    # NOTE: brain_data does not need to be copied to each worker with doParallel
    # Loop through imputed datasets and run analyses
    out_stats <- fit_fun(brain_data[, v])

    # Pool results
    pooled_stats <- vw_pool(out_stats, m = m, n_terms = n_terms,
      pvalue_method = "t-as-z", cov_eff = cov_eff)

    # Log errors (if any)
    if (is.character(pooled_stats)) {
      cat(paste0(v, "\t", pooled_stats, "\n"), file = log_file, append = TRUE)
      # & skip to the next value of v
      next
    }

    # Log warnings (if any)
    if (pooled_stats$warning != "") {
      cat(paste0(v, "\t", pooled_stats$warning, "\n"), file = log_file, append = TRUE)
    }

    # Write results to their respective FBM
    fbms$coef[, v] <- pooled_stats$coef
    fbms$se[, v]   <- pooled_stats$se
    fbms$p[, v]    <- pooled_stats$p # -1 * log10(pooled_stats$p) # convert later
    fbms$mfit[, v] <- pooled_stats$mfit
    fbms$resid[, v] <- pooled_stats$resid
    if (!is.null(cov_eff)) fbms$cov[, v] <- pooled_stats$cov
  }

  invisible(NULL)
}


#' @title Name of the p-value transformation required by a correction strategy
#'
#' @description
#' Maps the `mtc` argument of the `run_*` functions to the extra "statistic"
#' that [convert_to_mgh()] should write out: FDR-adjusted p-values for
#' `"fdr"`, or \eqn{-\log_{10}(p)} maps (the input of FreeSurfer's
#' `mri_surfcluster`) for `"mcz"`.
#'
#' @param mtc Multiple testing correction strategy: `"mcz"` or `"fdr"`.
#'
#' @returns A character string, one of `"fdr"` or `"-log10p"`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_pval_transform <- function(mtc) {
  switch(mtc,
    fdr = 'fdr',
    mcz = '-log10p',
    vw_error("Unknown multiple testing correction: {.val {mtc}}"))
}


#' @title Estimate the smoothness of the model residuals
#'
#' @description
#' Wrapper around [estimate_fwhm()] that clamps the estimate to the \[1, 30\]
#' range supported by the FreeSurfer Monte Carlo simulation tables, and reports
#' what happened.
#'
#' @param result_path Base path of the output files (where the residuals are).
#' @param hemi Hemisphere.
#' @param mask Vertices to include in the estimation.
#' @param fs_template FreeSurfer template.
#' @param verbose Logical.
#'
#' @returns The (clamped) FWHM estimate.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_estimate_smoothness <- function(result_path, hemi, mask, fs_template,
                                   verbose = TRUE) {

  # Estimate full-width half maximum (using FreeSurfer)
  fwhm <- estimate_fwhm(result_path = result_path,
                        hemi = hemi,
                        mask = mask,
                        fs_template = fs_template)

  # Clamp fwhm to [1, 30]
  fwhm_clamped <- min(max(fwhm, 1), 30)

  if (fwhm != fwhm_clamped) {
    direction <- if (fwhm > 30) "high. Reduced to 30." else "low. Increased to 1."
    vw_message("! estimated smoothness is {.val {fwhm}}, which is really {direction}",
               verbose = verbose)
    fwhm <- fwhm_clamped
  } else {
    vw_message("Estimated smoothness = {.val {fwhm}}", type = 'note', verbose = verbose)
  }

  fwhm
}


#' @title Apply cluster-wise correction to every result stack
#'
#' @description
#' Runs [compute_clusters()] (FreeSurfer's `mri_surfcluster`) on each stack of
#' p-values and collects the output cluster numbers into a single file-backed
#' matrix with one row per stack.
#'
#' @param result_path Base path of the output files.
#' @param stack_paths Character vector of stack paths to correct (one per model
#'   term).
#' @param hemi,fs_template Hemisphere and FreeSurfer template.
#' @param fwhm Smoothness estimate, see [vw_estimate_smoothness()].
#' @param FS_HOME FreeSurfer home directory.
#' @param mcz_thr,cwp_thr Monte Carlo and cluster-wise p-value thresholds.
#' @param n_verts Number of vertices in the template.
#' @param save_optional_cluster_info Logical, see [compute_clusters()].
#' @param mask Optional mask file passed to `mri_surfcluster`.
#' @param clust_name Suffix used for the cluster output container.
#' @param fs_verbose Logical, verbosity of the FreeSurfer calls.
#' @param verbose Logical.
#'
#' @returns A [bigstatsr::FBM] of cluster numbers (one row per stack), or `NULL`
#'   if the clusters could not be computed.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_correct_clusters <- function(result_path, stack_paths, hemi, fwhm, FS_HOME,
                                mcz_thr, cwp_thr, fs_template, n_verts,
                                save_optional_cluster_info = FALSE,
                                mask = NULL,
                                clust_name = 'clust',
                                fs_verbose = FALSE,
                                verbose = TRUE) {

  if (verbose) cli::cli_progress_step("Clusterwise correction", spinner = TRUE)

  ct_vw <- NULL

  for (stack_n in seq_along(stack_paths)) {

    ocn <- compute_clusters(stack_path = stack_paths[stack_n],
                            hemi = hemi,
                            fwhm = fwhm,
                            FS_HOME = FS_HOME,
                            mcz_thr = mcz_thr,
                            cwp_thr = cwp_thr,
                            fs_template = fs_template,
                            full_surfcluster_output = save_optional_cluster_info,
                            mask = mask,
                            verbose = fs_verbose)

    if (is.null(ocn)) break # did not compute clusters

    # else
    if (is.null(ct_vw)) {
      # create cluster storage (once)
      ct_vw <- build_output_fbm(result_path, clust_name,
                                nrow = length(stack_paths), ncol = n_verts)
    }

    ct_vw[stack_n, ] <- ocn
  }

  if (verbose) cli::cli_progress_done()

  ct_vw
}


#' @title List the intermediate cluster-correction files to delete
#'
#' @description
#' Collects the paths of the (large) intermediate files produced by the
#' cluster-wise correction, so that the caller can remove them on exit.
#'
#' @param result_path Base path of the output files.
#' @param outp_dir Output directory of the analysis.
#' @param clust_name Suffix of the cluster container whose backing file should
#'   be removed, or `NULL` to keep it.
#' @param masks Logical, whether to also remove the input / final mask files.
#'
#' @returns A character vector of file paths.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_cluster_files_to_remove <- function(result_path, outp_dir,
                                       clust_name = 'clust', masks = FALSE) {

  files_to_remove <- list.files(
    path = outp_dir,
    pattern = paste0("^", basename(result_path), ".*\\.cluster\\.summary$|^",
                     basename(result_path), ".*\\.-log10p\\.mgh$"),
    recursive = TRUE, full.names = TRUE)

  if (!is.null(clust_name)) {
    files_to_remove <- c(paste0(result_path, ".", clust_name, ".bk"),
                         files_to_remove)
  }

  if (masks) {
    files_to_remove <- c(files_to_remove,
      paste0(result_path, c('.finalMask.mgh', '.inputMask.mgh')))
  }

  files_to_remove
}

#' Describe the observation weights used in a model fit
#'
#' Builds a short, human-readable description of the observation weights, for
#' the console log and the `.model.summary.yml` output. Without this, a weighted
#' run is indistinguishable from an unweighted one in the saved results.
#'
#' @param weights The `weights` argument as supplied by the user: `NULL`, a
#'   single character string naming a column in the phenotype data, or a numeric
#'   vector of one weight per observation.
#' @param w Optional numeric vector of the weights actually used in the fit,
#'   i.e. after incomplete observations have been dropped. When supplied, the
#'   description also reports their sum and range.
#'
#' @return A single character string. `"none"` when `weights` is `NULL`,
#'   otherwise the source of the weights, followed by their effective sum and
#'   range when `w` is given.
#'
#' @keywords internal
vw_describe_weights <- function(weights, w = NULL) {

  if (is.null(weights)) return("none")

  desc <- if (is.character(weights)) {
    paste0("column '", weights, "'")
  } else {
    paste0("numeric vector (", length(weights), " value",
           if (length(weights) == 1) "" else "s", ")")
  }

  w <- suppressWarnings(as.numeric(w))
  w <- w[is.finite(w)]

  if (!length(w)) return(desc)

  paste0(desc, ", sum = ", signif(sum(w), 6),
         ", range = [", signif(min(w), 4), ", ", signif(max(w), 4), "]")
}
