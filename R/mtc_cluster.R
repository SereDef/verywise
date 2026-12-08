# =============================================================================
# Cluster-wise multiple testing correction with FreeSurfer (mtc = "mcz" or
# "rft"): smoothness (FWHM) estimation and cluster correction.
#
# Exported:
#   estimate_fwhm()
#   compute_clusters()
# Internal:
#   estimate_smoothness()
#   correct_clusters()
#   read_fwhm()
#   clamp_fwhm()
#   find_csd_table()
# =============================================================================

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
estimate_smoothness <- function(result_path, hemi, mask, fs_template,
                                   verbose = TRUE) {

  # Estimate full-width half maximum (using FreeSurfer)
  fwhm <- estimate_fwhm(result_path = result_path,
                        hemi = hemi,
                        mask = mask,
                        fs_template = fs_template)

  # Clamp to the range cluster-wise correction can use, see `clamp_fwhm()`,
  # which also reports when the estimate had to be adjusted
  fwhm_clamped <- clamp_fwhm(fwhm, verbose = verbose)

  if (isTRUE(all.equal(fwhm, fwhm_clamped))) {
    vw_message("Estimated smoothness = {.val {fwhm}}", type = 'note', verbose = verbose)
  }

  fwhm_clamped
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
#' @param fwhm Smoothness estimate, see [estimate_smoothness()].
#' @param FS_HOME FreeSurfer home directory.
#' @param method Which cluster-wise correction to apply: `"mcz"` (FreeSurfer
#'   Monte Carlo simulations) or `"rft"` (Gaussian random field theory), see
#'   [compute_clusters()].
#' @param mcz_thr,cwp_thr Cluster-forming and cluster-wise p-value thresholds.
#' @param n_verts Number of vertices in the template.
#' @param save_optional_cluster_info Logical, see [compute_clusters()].
#' @param mask Optional mask file passed to `mri_surfcluster`.
#' @param clust_name Suffix used for the cluster output container. Defaults to
#'   the method-specific name in `MTC_CLUST_NAMES`, so that several methods can
#'   be applied in one run without overwriting each other.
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
correct_clusters <- function(result_path, stack_paths, hemi, fwhm, FS_HOME,
                                mcz_thr, cwp_thr, fs_template, n_verts,
                                method = c("mcz", "rft"),
                                save_optional_cluster_info = FALSE,
                                mask = NULL,
                                clust_name = NULL,
                                fs_verbose = FALSE,
                                verbose = TRUE) {

  method <- match.arg(method)
  clust_name <- clust_name %||% MTC_CLUST_NAMES[[method]]

  if (verbose) {
    cli::cli_progress_step("Clusterwise correction ({toupper(method)})",
                           spinner = TRUE)
  }

  ct_vw <- NULL

  for (stack_n in seq_along(stack_paths)) {

    ocn <- compute_clusters(stack_path = stack_paths[stack_n],
                            hemi = hemi,
                            fwhm = fwhm,
                            FS_HOME = FS_HOME,
                            method = method,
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


#' @title Estimate full-width half maximum (FWHM)
#'
#' @description
#' This function is a wrapper for the FreeSurfer command \code{mris_fwhm}. It
#' estimates the full-width half maximum (FWHM) of the brain data based on the
#' residuals of your model.
#'
#' @param result_path : path where model residuals are stored and where results
#'    are generated: this includes two files:
#'    "hemi.measure.fwhm.dat" and "hemi.measure.finamMask.mgh".
#' @param hemi : hemisphere.
#' @param mask : apply a mask (default = cortical mask + excluding problematic vertices)
#' @param fs_template : (default = "fsaverage") data template.
#' @param verbose : (default = FALSE) verbosity.
#'
#' @return An integer FWHM value
#' @export
#'
estimate_fwhm <- function(result_path,
                          hemi,
                          mask = NULL,
                          fs_template = "fsaverage",
                          verbose = FALSE) {
  
  if (verbose) cli::cli_progress_step("Estimate data smoothness for multiple testing correction")

  fwhm_estim_path <- paste0(result_path, ".fwhm.dat")
  final_mask_path <- paste0(result_path, ".finalMask.mgh")

  resid_mgh_path <- paste0(result_path, ".residuals.mgh")

  args <- c("--i", resid_mgh_path,
            "--hemi", hemi,
            "--subject", fs_template,
            "--prune",
            "--cortex",
            "--dat", fwhm_estim_path,
            "--out-mask", final_mask_path)

  if (!is.null(mask)) {
    mask_mgh_path <- paste0(result_path, ".inputMask.mgh")
    write_mask_mgh(mask, fs_template = fs_template, file_name = mask_mgh_path)
    args <- c(args, "--mask", mask_mgh_path)
  }

  # Arguments are quoted so that paths with spaces (or other characters that
  # are special to the shell) are passed through intact
  system2("mris_fwhm", args = shQuote(args),
          stdout = if (verbose) "" else FALSE)

  fwhm <- tryCatch(
    round(read_fwhm(fwhm_estim_path)),
    error = function(e) {
      vw_message(c("!" = "{.code mris_fwhm} did not run correctly.",
                   "i" = "Expected its output in {.file {fwhm_estim_path}}."),
                 verbose = TRUE)
      NA_real_
    })

  return(fwhm)
}


#' Read a smoothness estimate written by `mris_fwhm`
#' @param file Path of a `.fwhm.dat` file.
#' @returns The FWHM, in mm.
#' @noRd
read_fwhm <- function(file) {
  scan(file, what = numeric(), n = 1L, quiet = TRUE)
}


#' @title Clamp a smoothness estimate to the usable range
#'
#' @description
#' Restricts a FWHM estimate to \[1, 30\] mm, reporting when it had to.
#'
#' Both cluster-wise correction methods need this. `"mcz"` can only look up the
#' Monte Carlo tables FreeSurfer ships, which exist for `fwhm01` to `fwhm30`,
#' so an out-of-range value silently finds no table at all. `"rft"` takes the
#' smoothness as a continuous value, but a degenerate one (say 0.5 mm, below the
#' average vertex spacing) makes the random field approximation meaningless.
#'
#' @param fwhm Numeric smoothness estimate, in mm.
#' @param verbose Logical. Whether to report a clamped value.
#'
#' @returns The clamped FWHM.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
clamp_fwhm <- function(fwhm, verbose = TRUE) {

  if (length(fwhm) != 1L || !is.numeric(fwhm) || !is.finite(fwhm)) {
    vw_error(c("x" = "Could not determine the data smoothness (FWHM).",
               "i" = "Got {.val {fwhm}}, expected a single finite number.",
               ">" = "Cluster-wise correction needs a smoothness estimate; use
                      {.code mtc = \"fdr\"} if it cannot be estimated."))
  }

  clamped <- min(max(fwhm, 1), 30)

  if (!isTRUE(all.equal(fwhm, clamped))) {
    direction <- if (fwhm > 30) "high. Reduced to 30." else "low. Increased to 1."
    vw_message("! smoothness estimate is {.val {fwhm}}, which is really {direction}",
               verbose = verbose)
  }

  clamped
}


#' @title Locate the Monte Carlo simulation table for a correction
#'
#' @description
#' Builds the path of the FreeSurfer Cluster Simulation Data (CSD) file that
#' `mri_surfcluster --csd` needs, and says whether it exists.
#'
#' @param FS_HOME FreeSurfer home directory.
#' @param fs_template,hemi Template and hemisphere.
#' @param fwhm Smoothness estimate, in mm.
#' @param csd_sign One of `"abs"`, `"pos"`, `"neg"`.
#' @param mcz_thr Cluster-forming threshold, as \eqn{-10 \times \log_{10}(p)}.
#'
#' @details
#' These tables are produced by `mri_glmfit --sim` and FreeSurfer only
#' distributes them for `fsaverage`, at integer smoothness values 1 to 30. The
#' path encodes every one of those choices, which is why availability can only
#' be established once the smoothness has been estimated.
#'
#' Pulled out of [compute_clusters()] so that the pipelines can ask the question
#' *before* committing to a method, and fall back to `"rft"` when the answer is
#' no (see [correct_and_summarize()]).
#'
#' @returns A `list` with the `file` path and a logical `available`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
find_csd_table <- function(FS_HOME, fs_template, hemi, fwhm, csd_sign = "abs",
                       mcz_thr = 30) {

  # Format the threshold and the FWHM the way the table tree does.
  # NOTE: rounded, not truncated: a smoothness of 10.9 belongs to the `fwhm11`
  # table, not `fwhm10`. This only matters for non-integer estimates, i.e. the
  # averaged FWHM in `run_vw_meta()`.
  mcz_thr_str <- paste0("th", mcz_thr)
  fwhm_str <- paste0("fwhm", sprintf("%02d", round(fwhm)))

  file <- file.path(FS_HOME, "average", "mult-comp-cor", fs_template, hemi,
                    "cortex", fwhm_str, csd_sign, mcz_thr_str, "mc-z.csd")

  list(file = file, available = file.exists(file))
}


#' @title Compute significant clusters of vertices
#'
#' @description
#' This function is a wrapper for the FreeSurfer command \code{mri_surfcluster}.
#' It computes the clusters of significant vertices, and their cluster-wise
#' p-values, either from FreeSurfer's pre-computed Monte Carlo simulations
#' (`method = "mcz"`) or from Gaussian random field theory
#' (`method = "rft"`).
#'
#' @param stack_path : path where this term's p values are stored and where
#'    results are generated.
#' @param hemi : hemisphere.
#' @param fwhm : full-width half maximum estimate of data smoothness.
#' @param FS_HOME : FreeSurfer directory, i.e. \code{$FREESURFER_HOME}
#' @param fs_template : (default = "fsaverage") data template.
#' @param method : (default = "mcz") how the cluster-wise p-values are obtained:
#'   \itemize{
#'     \item `"mcz"`: FreeSurfer's pre-computed **M**onte **C**arlo
#'       **Z**-simulation tables (`--csd`). Only available for templates that
#'       ship Cluster Simulation Data, i.e. `fsaverage` (see Details).
#'     \item `"rft"`: closed-form Gaussian **r**andom **f**ield **t**heory
#'       (`--fwhm`). Needs no simulation tables, so it works at any
#'       `fs_template`.
#'   }
#' @param mcz_thr : (default = 30) the cluster-forming threshold, expressed as
#' \eqn{-10 \times \log_{10}(p)}. For `method = "mcz"` any of the following are
#' accepted (equivalent values separated by `/`):
#'  * 13 / 1.3 / 0.05,
#'  * 20 / 2.0 / 0.01,
#'. * 23 / 2.3 / 0.005,
#'  * 30 / 3.0 / 0.001, \* default
#'  * 33 / 3.3 / 0.0005,
#'  * 40 / 4.0 / 0.0001.
#'
#' For `method = "rft"` the threshold is continuous, so any value is accepted.
#' @param cwp_thr : (default = 0.025, when both hemispheres are ran, else 0.05)
#' the cluster-wise p-value threshold on top of all corrections. Set to `0` to
#' report every cluster without pruning.
#' @param csd_sign : (default = "abs") one of `"abs"`, `"pos"` or `"neg"`.
#' @param full_surfcluster_output : (default = FALSE) whether to save additional
#'   files: \code{.cluster.mgh}: a map of cluster-wise significances
#'   files: \code{.voxel.mgh}: a map of corrected voxel-wise significance
#'     (only for `method = "mcz"`, see Details)
#'   files: \code{.ocn.annot}: output clusters as an annotation
#'   files: \code{.masked.mgh}: input with non-clusters set to 0
#' @param mask : apply a mask (default = cortical mask + excluding problematic vertices)
#' @param verbose : (default = FALSE) verbosity.
#'
#' @details
#' Both methods call the same FreeSurfer tool and write the same set of output
#' files; only the null distribution of the cluster size differs. The file names
#' carry an infix that identifies the method (`cache` for `"mcz"`, FreeSurfer's
#' own convention for the cached simulations, and `grf` for `"rft"`) so that
#' results from both can coexist in a single output directory.
#'
#' `method = "mcz"` needs a `mc-z.csd` table for the exact combination of
#' template, hemisphere, smoothness and threshold. FreeSurfer only distributes
#' these for `fsaverage`; for any other template this function emits a message
#' and returns `NULL` (unless you generate the tables yourself with
#' `mri_glmfit --sim`). `method = "rft"` has no such requirement.
#'
#' Note that `--vwsig` (the corrected vertex-wise significance map) is only
#' available with `--csd`, so it is silently skipped when
#' `method = "rft"` and `full_surfcluster_output = TRUE`.
#'
#' @export
#'
compute_clusters <- function(stack_path,
                             hemi,
                             fwhm,
                             FS_HOME,
                             fs_template = "fsaverage",
                             method = c("mcz", "rft"),
                             cwp_thr = 0.025,
                             mcz_thr = 30,
                             csd_sign = "abs",
                             full_surfcluster_output = FALSE,
                             mask = NULL,
                             verbose = FALSE) {

  # Compute cluster-wise pvalues
  # (i.e. pvalue of the cluster corrected for multiple comparisons

  method <- match.arg(method)

  # Guard the smoothness here rather than in the callers, so that every entry
  # point benefits: the `run_*` pipelines, `run_vw_meta()` (which averages the
  # FWHM of its input studies instead of estimating one), and anyone calling
  # this function directly.
  fwhm <- clamp_fwhm(fwhm)

  # -- Method-specific arguments and output prefix -----------------------------
  if (method == "mcz") {

    csd <- find_csd_table(FS_HOME = FS_HOME, fs_template = fs_template, hemi = hemi,
                      fwhm = fwhm, csd_sign = csd_sign, mcz_thr = mcz_thr)

    if (!csd$available) {
      # The `run_*` pipelines test this up front and fall back to `"rft"`, so
      # reaching here means `compute_clusters()` was called directly.
      vw_message(c(
        "!" = "No cluster simulation data (CSD) found for the {.field {fs_template}} template.",
        "i" = "Looked for {.file {csd$file}}",
        ">" = "Use the default `fsaverage` template, run {.code mri_glmfit --sim}
              with {.field {fs_template}} to generate the CSD, or use
              {.code method = \"rft\"}, which needs no simulation tables."
      ), verbose = TRUE)
      return(NULL)
    }

    # The CSD file supplies the threshold, hemisphere and subject
    method_args <- c("--csd", csd$file)

  } else {

    # Gaussian random field theory: `mri_surfcluster` derives the cluster-size
    # null analytically from the smoothness, so we must supply the
    # cluster-forming threshold, sign, subject and hemisphere ourselves (these
    # normally come from the CSD file).
    method_args <- c(
      "--fwhm", fwhm,            # in mm, as estimated by `mris_fwhm`
      "--thmin", mcz_thr / 10,   # GRF expects a -log10(p) threshold
      "--sign", csd_sign,
      "--subject", fs_template,
      "--hemi", hemi
    )
  }

  outp_prefix <- paste0(stack_path, ".", MTC_FILE_INFIX[[method]],
                        ".th", mcz_thr, ".", csd_sign, ".sig.")

  pval_mgh_file <- paste0(stack_path, ".-log10p.mgh")

  outp_files <- list("ocn" = paste0(outp_prefix, "ocn.mgh"),
                     "sum" = paste0(outp_prefix, "cluster.summary"))

  # -- Build command -----------------------------------------------------------
  args <- c(
    "--in",  pval_mgh_file,
    method_args,
    "--ocn", outp_files[["ocn"]], # cluster number
    "--sum", outp_files[["sum"]], # text summary file
    "--annot", "aparc", # report annotation for max vertex
    "--cwpvalthresh", cwp_thr, # clusterwise threshold
    "--no-fixmni", # <do not> fix MNI talairach coordinates
    "--surf", "white" # get coorindates from surface (white)
  )

  if (full_surfcluster_output) {
    other_files <- list(
      "cwsig"  = paste0(outp_prefix, "cluster.mgh"),
      "vwsig"  = paste0(outp_prefix, "voxel.mgh"),
      "oannot" = paste0(outp_prefix, "ocn.annot"),
      "o"      = paste0(outp_prefix, "masked.mgh")
    )
    args <- c(args,
      "--cwsig",  other_files[["cwsig"]],
      "--oannot", other_files[["oannot"]],
      "--o",      other_files[["o"]]
    )
    # `--vwsig` requires `--csd`: mri_surfcluster errors out without it
    if (method == "mcz") args <- c(args, "--vwsig", other_files[["vwsig"]])
  }

  args <- c(args, if (!is.null(mask)) c("--mask", mask) else "--cortex")

  # -- Run and capture output --------------------------------------------------
  # stderr is captured separately: suppress the known "seed not set" warning
  # but surface any real errors to the user
  stderr_file <- tempfile("mri_surfcluster_stderr_")
  on.exit(unlink(stderr_file), add = TRUE)

  exit_code <- system2(
    command = "mri_surfcluster",
    args = shQuote(args),                 # keep paths with spaces intact
    stdout = if (verbose) "" else FALSE,  # "" -> print, FALSE -> discard
    stderr = stderr_file                  # always capture, never blindly discard
  )

  # -- Handle stderr -----------------------------------------------------------
  stderr_lines <- readLines(stderr_file, warn = FALSE)

  # Filter the known harmless warnings
  harmless_warnings  <- c(
    "supposed to be reproducible but seed not set",
    "reading colortable from annotation file",
    "colortable with 36 entries read")

  noise_pattern <- paste(harmless_warnings, collapse = "|")
  real_errors   <- stderr_lines[!grepl(noise_pattern, stderr_lines, fixed = FALSE)]
  real_errors   <- real_errors[nzchar(trimws(real_errors))]  # drop blank lines

  # -- Check exit code ---------------------------------------------------------
  if (exit_code != 0) {
    abort_msg <- c("mri_surfcluster failed with exit code {exit_code}.",
                   "i" = "Method: {.val {method}}, stack: {.file {basename(stack_path)}}")
    
    if (length(real_errors) > 0) {
      abort_msg <- c(abort_msg, "x" = paste(real_errors, collapse = "\n"))
    } else {
      abort_msg <- c(abort_msg, "i" = "No stderr captured. Try re-running {.code compute_clusters}.")
    }

    cli::cli_abort(abort_msg)
  }

  if (length(real_errors) > 0) {
    vw_message(c("!" = "mri_surfcluster stderr:",
      stats::setNames(real_errors, rep("x", length(real_errors)))), verbose = TRUE)
  }
  
  ocn_map <- load_mgh(outp_files[["ocn"]])

  return(ocn_map)
}
