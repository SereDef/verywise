# =============================================================================
# Multiple testing correction: the strategies understood by the `mtc`
# argument, and the driver that applies them after model fitting.
# Cluster-wise methods live in `mtc_cluster.R`, TFCE in `mtc_tfce.R`.
#
# Internal:
#   correct_and_summarize()
#   get_pval_transforms()
#   get_applied_mtc()
#   list_cluster_files_to_remove()
# Constants:
#   MTC_METHODS
#   MTC_CLUSTER_METHODS
#   MTC_TFCE_SUPPORT
#   MTC_CLUST_NAMES
#   MTC_FILE_INFIX
# =============================================================================


# Multiple testing correction strategies understood by the `mtc` argument of the
# `run_*` functions, in canonical (output) order. See `check_mtc()`.
MTC_METHODS <- c("mcz", "rft", "fdr", "tfce")


# The subset of `MTC_METHODS` that performs cluster-wise correction by calling
# FreeSurfer's `mri_surfcluster` (see `compute_clusters()`). Both need a
# smoothness (FWHM) estimate and a working FreeSurfer installation.
MTC_CLUSTER_METHODS <- c("mcz", "rft")


# Which pipelines accept `mtc = "tfce"`, and when they do not, *why* not. The
# reason is what `check_mtc()` turns into an error message, because the two
# refusals are not interchangeable: "cost" is about how the model is fitted,
# "nodata" about what the pipeline is ever given. Keyed by `call_fn`, so that
# the name in the message and the decision behind it cannot disagree.
#
#   "yes"    - supported: closed-form, vectorized over vertices
#   "cost"   - one model per vertex, so a permutation null is unaffordable
#   "nodata" - never sees individual-level data, so there is nothing to permute
#
# A new pipeline has to be registered here, or `check_mtc()` will refuse to
# guess on its behalf.
MTC_TFCE_SUPPORT <- c(
  run_vw_lm         = "yes",
  run_vw_fastlmm    = "yes",
  run_vw_lmm        = "cost",
  run_vw_slowlmm    = "cost",
  run_voxw_lmm      = "cost",
  run_vw_meta       = "nodata",
  run_vw_fed_aggr   = "nodata",
  # Not a pipeline: an internal helper that re-validates an `mtc` its caller
  # has already checked, so it places no restriction of its own.
  get_pval_transforms = "yes"
)


# Name of the output container (and `.bk` file) holding the cluster numbers of
# each cluster-wise correction method.
MTC_CLUST_NAMES <- c(mcz = "mcz_clust", rft = "rft_clust")


# Infix used in the `mri_surfcluster` output file names, per method. `cache` is
# FreeSurfer's own convention for the pre-computed Monte Carlo (CSD) tables; we
# use `grf` for the Gaussian random field correction so that the two can live
# side by side in one output directory.
MTC_FILE_INFIX <- c(mcz = "cache", rft = "grf")


#' @title Apply every requested cluster-wise correction and summarize the results
#'
#' @description
#' The post-processing step shared by all `run_*` pipelines. `mtc` may request
#' several cluster-wise methods (currently `"mcz"` and `"rft"`); this estimates
#' the residual smoothness **once**, runs each method into its own output
#' container, prints and collects a per-method summary, and returns the list of
#' intermediate files the caller should delete on exit.
#'
#' When no cluster-wise method is requested (e.g. `mtc = "fdr"`), it falls back
#' to `summarize_model_est()` and returns empty clean-up information.
#'
#' @param out The named list of result containers, see [build_output_fbms()].
#'   Cluster containers are added to it under the names in `clust_names`.
#' @param mtc Character vector of correction strategies, see [check_mtc()].
#' @param result_path Base path of the output files.
#' @param outp_dir Output directory of the analysis.
#' @param term_names Character vector of model term names (for the summary).
#' @param stack_paths Character vector of stack paths to correct. Default: one
#'   per term, `<result_path>.stack<i>`.
#' @param hemi,fs_template Hemisphere and FreeSurfer template.
#' @param n_verts Number of vertices in the template.
#' @param fwhm Smoothness estimate. If `NULL` (default) it is estimated from the
#'   model residuals with [estimate_smoothness()]; pass a value when it comes
#'   from elsewhere (as in [run_vw_meta()], which averages the input studies).
#' @param good_verts Vertices to use when estimating the smoothness. Only
#'   needed when `fwhm` is `NULL`.
#' @param FS_HOME FreeSurfer home directory.
#' @param mcz_thr,cwp_thr Cluster-forming and cluster-wise p-value thresholds.
#' @param save_optional_cluster_info Logical, see [compute_clusters()].
#' @param clust_names Named character vector mapping method to output container
#'   name. Defaults to `MTC_CLUST_NAMES`.
#' @param mask Mask file passed to `mri_surfcluster`, or `NULL`. Default:
#'   `<result_path>.finalMask.mgh`, written by the smoothness estimation.
#' @param remove_clust_bk Logical, whether the cluster backing files should be
#'   listed for deletion. `FALSE` in [run_vw_meta()], which keeps them.
#' @param remove_masks Logical, whether to also delete the mask files. Defaults
#'   to `!save_optional_cluster_info`.
#' @param extra_info Optional named list spliced into each method's entry of the
#'   returned `cluster_correction` information.
#' @param fs_verbose Logical, verbosity of the FreeSurfer calls.
#' @param verbose Logical.
#'
#' @returns A `list` with
#' \describe{
#'   \item{`out`}{the input `out`, with one cluster container added per method
#'     that succeeded.}
#'   \item{`results`}{the model results summary, for the yaml output.}
#'   \item{`cluster_correction`}{per-method correction settings, for the yaml
#'     output, or `""` when no cluster-wise correction was applied.}
#'   \item{`fwhm`}{the smoothness actually used (estimated or supplied).}
#'   \item{`mtc`}{the corrections actually applied, which is the request with
#'     any unavailable cluster method substituted (see above). The callers put
#'     this in the yaml summary, so it records what ran rather than what was
#'     asked for.}
#'   \item{`methods`}{the methods that produced clusters.}
#'   \item{`files_to_remove`}{character vector for the caller to pass to
#'     [remove_files()] in an `on.exit()` call.}
#' }
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
correct_and_summarize <- function(out, mtc, result_path, outp_dir,
                                     term_names,
                                     stack_paths = paste0(result_path, ".stack",
                                                          seq_along(term_names)),
                                     hemi, fs_template, n_verts,
                                     fwhm = NULL, good_verts = NULL,
                                     FS_HOME = Sys.getenv("FREESURFER_HOME"),
                                     mcz_thr = 30, cwp_thr = 0.025,
                                     save_optional_cluster_info = FALSE,
                                     clust_names = MTC_CLUST_NAMES,
                                     mask = paste0(result_path, ".finalMask.mgh"),
                                     remove_clust_bk = TRUE,
                                     remove_masks = !save_optional_cluster_info,
                                     extra_info = NULL,
                                     fs_verbose = FALSE,
                                     verbose = TRUE) {

  cluster_methods <- intersect(MTC_CLUSTER_METHODS, mtc)

  # No cluster-wise correction requested: nothing was written, so there is also
  # nothing to clean up
  if (!length(cluster_methods)) {
    return(list(out = out,
                results = summarize_model_est(coef = out$coef,
                                                 term_names = term_names,
                                                 verbose = verbose),
                cluster_correction = '',
                fwhm = fwhm,
                mtc = get_applied_mtc(mtc, character(0)),
                methods = character(0),
                files_to_remove = character(0)))
  }

  # Estimate full-width half maximum (using FreeSurfer). Shared by every
  # cluster-wise method, so this only happens once per run.
  fwhm <- if (is.null(fwhm)) {
    estimate_smoothness(result_path = result_path, hemi = hemi,
      mask = good_verts, fs_template = fs_template, verbose = verbose)
  } else {
    # Supplied by the caller (e.g. averaged over studies in `run_vw_meta()`), so
    # clamp it here, once, rather than once per method inside `compute_clusters()`
    clamp_fwhm(fwhm, verbose = verbose)
  }

  # Monte Carlo correction needs a simulation table for this exact combination
  # of template, hemisphere, smoothness and threshold, and FreeSurfer only
  # ships those for `fsaverage`. Rather than asking for cluster-wise correction
  # and silently getting none, fall back to random field theory, which needs no
  # tables and tests the same hypothesis.
  #
  # NOTE: this has to happen *after* the smoothness is estimated, because the
  # table path depends on it.
  if ("mcz" %in% cluster_methods) {

    csd <- find_csd_table(FS_HOME = FS_HOME, fs_template = fs_template, hemi = hemi,
                      fwhm = fwhm, mcz_thr = mcz_thr)

    if (!csd$available) {

      vw_message(c(
        "!" = "No Monte Carlo simulation table for {.field {fs_template}} at
               smoothness {.val {fwhm}}, so {.val mcz} cannot run.",
        "i" = "Looked for {.file {csd$file}}",
        ">" = "Using {.val rft} instead: it derives the same cluster-wise
               correction from the estimated smoothness and needs no tables.
               Results are written as {.file *.grf.*} and reported under
               {.field rft}."), verbose = verbose)

      # Reset the request itself, so that everything downstream -- the output
      # names and the summary -- simply reports `rft`
      mtc <- unique(c(setdiff(mtc, "mcz"), "rft"))
      cluster_methods <- MTC_CLUSTER_METHODS[MTC_CLUSTER_METHODS %in% mtc]
    }
  }

  results <- list()
  info <- list()
  done <- character(0)

  for (method in cluster_methods) {

    ct_vw <- correct_clusters(result_path = result_path,
      stack_paths = stack_paths,
      hemi = hemi,
      fwhm = fwhm,
      FS_HOME = FS_HOME,
      method = method,
      mcz_thr = mcz_thr,
      cwp_thr = cwp_thr,
      fs_template = fs_template,
      n_verts = n_verts,
      save_optional_cluster_info = save_optional_cluster_info,
      mask = mask,
      clust_name = clust_names[[method]],
      fs_verbose = fs_verbose,
      verbose = verbose)

    # e.g. `mcz` without the CSD tables for this template
    if (is.null(ct_vw)) next

    out[[clust_names[[method]]]] <- ct_vw

    results[[method]] <- summarize_model_clusters(coef = out$coef,
      clust = ct_vw, term_names = term_names, result_path = result_path,
      stack_paths = stack_paths, method = method, verbose = verbose)

    info[[method]] <- c(extra_info,
      list('fwhm' = fwhm,
           'cluster_forming_threshold' = mcz_thr,
           'cwp_threshold' = cwp_thr))

    done <- c(done, method)
  }

  # The intermediate files (-log10p maps, cluster summaries, masks) are written
  # as soon as a cluster-wise method is *requested*, so they must be cleaned up
  # even when every method bailed out (e.g. `mcz` without the CSD tables for the
  # estimated smoothness). Only the cluster backing files depend on a method
  # having actually succeeded.
  files_to_remove <- list_cluster_files_to_remove(result_path, outp_dir,
    clust_name = if (remove_clust_bk && length(done)) clust_names[done] else NULL,
    masks = remove_masks)

  # Every requested method bailed out: report plain estimates instead
  if (!length(done)) {
    return(list(out = out,
                results = summarize_model_est(coef = out$coef,
                                                 term_names = term_names,
                                                 verbose = verbose),
                cluster_correction = '',
                fwhm = fwhm,
                mtc = get_applied_mtc(mtc, character(0)),
                methods = character(0),
                files_to_remove = files_to_remove))
  }

  list(out = out,
       results = results,
       cluster_correction = info,
       fwhm = fwhm,
       mtc = get_applied_mtc(mtc, done),
       methods = done,
       files_to_remove = files_to_remove)
}


#' @title Names of the p-value transformations required by the correction strategies
#'
#' @description
#' Maps the `mtc` argument of the `run_*` functions to the extra "statistics"
#' that [convert_to_mgh()] should write out: FDR-adjusted p-values for
#' `"fdr"`, and \eqn{-\log_{10}(p)} maps (the input of FreeSurfer's
#' `mri_surfcluster`) for `"mcz"` and `"rft"`.
#'
#' Since `mtc` may name several strategies, this returns a (possibly empty)
#' *vector*, which the callers splice into the `stat_names` of
#' [convert_to_mgh()].
#'
#' @param mtc Character vector of correction strategies, see [check_mtc()].
#'
#' @returns A character vector containing any of `"fdr"` and `"-log10p"`.
#'   `"tfce"` needs no extra transformation here: it builds its own maps from
#'   the permutation null.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
get_pval_transforms <- function(mtc) {

  mtc <- check_mtc(mtc, call_fn = "get_pval_transforms")

  # Always a character vector (possibly empty), never NULL, so that callers can
  # splice it into `stat_names` without type surprises
  c(character(0),
    # Both cluster-wise methods read the same -log10(p) map, so it is only
    # written once even when both are requested
    if (any(MTC_CLUSTER_METHODS %in% mtc)) "-log10p",
    if ("fdr" %in% mtc) "fdr")
}


#' @title The corrections that were actually applied
#'
#' @param mtc The (possibly already substituted) requested strategies.
#' @param done The cluster-wise methods that produced clusters.
#'
#' @returns `mtc` in canonical order, with any cluster-wise method that did not
#'   actually run dropped. Non-cluster strategies (`"fdr"`, `"tfce"`) always run
#'   when requested, so they pass through.
#'
#' @keywords internal
#' @noRd
get_applied_mtc <- function(mtc, done) {
  applied <- c(setdiff(mtc, MTC_CLUSTER_METHODS), done)
  MTC_METHODS[MTC_METHODS %in% applied]
}


#' @title List the intermediate cluster-correction files to delete
#'
#' @description
#' Collects the paths of the (large) intermediate files produced by the
#' cluster-wise correction, so that the caller can remove them on exit.
#'
#' @param result_path Base path of the output files.
#' @param outp_dir Output directory of the analysis.
#' @param clust_name Suffix(es) of the cluster container(s) whose backing file
#'   should be removed, or `NULL` to keep them. Accepts a vector, so that a run
#'   applying several cluster-wise methods can clean up after all of them.
#' @param masks Logical, whether to also remove the input / final mask files.
#'
#' @returns A character vector of file paths.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
list_cluster_files_to_remove <- function(result_path, outp_dir,
                                       clust_name = MTC_CLUST_NAMES,
                                       masks = FALSE) {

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
