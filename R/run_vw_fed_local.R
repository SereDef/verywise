# =============================================================================
# Local step of the federated analysis: run_vw_fed_local() computes the summary
# statistics of one site, and compress_local() packs them up to send to the
# aggregator.
#
# Exported:
#   run_vw_fed_local()
#   compress_local()
# =============================================================================

#' @title Run vertex-wise linear model on local site data
#'
#' @description
#' This the "local" function for conducting a distributed linear model
#' analyses on brain surface metrics. It will first check use inputs, prepare
#' the phenotype data and compute vertex-wise sufficient statistics for the
#' specified hemisphere. These can be then compressed, shared and finally
#' aggregated using using the \code{\link{run_vw_fed_aggr}} function.
#'
#' @param site_name A character string indicating the site name or ID.
#' @param formula A model formula object. This should specify a linear
#'   model. The outcome variable should be one of the
#'   supported brain surface metrics (see Details). Example:
#'   \code{vw_thickness ~ age * sex + ethnicity}.
#' @param pheno Either a \code{data.frame}/\code{tibble} containing the
#'   "phenotype" data (i.e., already loaded in the global environment), or a
#'   string specifying the file path to phenotype data. Supported file formats:
#'   .rds, .csv, .txt, .sav (SPSS).
#'   The data contain all the variables specified in the left-hand side of the 
#'   \code{formula} (i.e., after the `~`) plus the \code{folder_id} column.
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
#' @param seed Integer specifying the random seed for reproducibility
#'   Default: 3108.
#' @param n_cores Integer specifying the number of CPU cores for parallel
#'   processing.
#'   Default: 1.
#' @param chunk_size Integer specifying the number of vertices processed per
#'   chunk in parallel operations. Larger values use more memory but may be
#'   faster.
#'   Default: 1000.
#' @param fwhm Numeric value specifying the full-width half-maximum for
#'   smoothing kernel. This is used to read FreeSurfer files. Default: 10.
#' @param save_ss Logical indicating whether to save the super-subject matrix
#'  ("ss") as an .rds file that can be then re-used in future analyses. This can
#'  also be a character string specifying the directory where ss should be saved.
#'  When \code{TRUE}, the ss matrix will be saved in \code{<outp_dir>/ss} by
#'  default. Default: \code{FALSE}.
#' @param verbose Logical indicating whether to display progress messages.
#'   Default: \code{TRUE}.
#'
#' @details
#' The function does not currently support multiple imputed datasets or IPW weights
#' (this is for future development)
#' 
#' \strong{Supported Brain Surface Metrics:}
#' The outcome specified in \code{formula} should be a brain surface metric
#' among:
#' \itemize{
#'   \item \code{vw_thickness} - Cortical thickness
#'   \item \code{vw_area} - Cortical surface area (white  surface)
#'   \item \code{vw_area.pial} - Cortical surface area (pial surface)
#'   \item \code{vw_curv} - Mean curvature
#'   \item \code{vw_jacobian_white} - Jacobian determinant (white surface)
#'   \item \code{vw_pial} - Pial surface coordinates
#'   \item \code{vw_pial_lgi} - Local gyrification index (pial surface)
#'   \item \code{vw_sulc} - Sulcal depth
#'   \item \code{vw_volume} - Gray matter volume
#'   \item \code{vw_w_g.pct} - White/gray matter intensity ratio
#'   \item \code{vw_white.H} - Mean curvature (white surface)
#'   \item \code{vw_white.K} - Gaussian curvature (white surface)
#' }
#'
#' \strong{Parallel processing:}
#' The \code{verywise} package employs a carefully designed parallelization
#' strategy to maximize computational efficiency while avoiding the
#' performance penalties associated with nested parallelization.
#' Left and right cortical hemispheres are processed sequentially by default.
#' Parallel processing of the two hemispheres (and/or different metrics, models)
#' should be handled by the user (e.g., using SLURM job arrays or similar,
#' see vignette on parallelization).
#' Within each hemisphere, vertices are divided into chunks of size
#' \code{chunk_size} and processed in parallel across \code{n_cores} workers
#' (when \code{n_cores > 1}). When multiple imputed datasets are present,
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
#' @return A list of site-specific information summary matrices, of which
#' some are (\code{bigstatsr::FBM} objects). These should be compressed
#' before sending them to the aggregation center.
#'
#' @note
#' \itemize{
#'   \item Large datasets may require substantial memory. Consider adjusting
#'     \code{chunk_size} and \code{n_cores} based on your system specifications.
#'   \item For reproducibility, always specify a \code{seed}.
#' }
#'
#' @seealso
#' \code{\link{compute_site_moments}} for vertex-chunk modeling,
#'
#'
#' @author Serena Defina, 2026.
#'
#' @importFrom foreach %dopar%
#' 
#' @export
#'
run_vw_fed_local <- function( 
  # Basic settings
  site_name,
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
  fwhm = 10,
  # Reproducibility and parallel processing
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  save_ss = FALSE,
  verbose = TRUE) {
  
  vw_init_message('Distributed linear mixed model (step 1: local)', verbose = verbose)
  
  # Check user input ===========================================================

  hemi <- match.arg(hemi)
  measure <- check_formula(formula)
  model_desc <- paste(as.character(formula)[c(1,3)], collapse = ' ') # Only lhs

  # TODO enforce site_name; define term names to ensure harmonisation
  if (is.null(site_name)) { vw_error('Please specify the name of the local site') }

  vw_message('* Outcome: {.val2 {get_outcome_name(hemi, measure)}}', verbose = verbose)
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)
  vw_message('* Site:    {.val2 {site_name}}', verbose = verbose)
  
  vw_message("User input validation and set-up", type='step', verbose = verbose)

  # Path specifications
  if (verbose) cli::cli_progress_step('Input and output paths', spinner=TRUE)

  subj_dir <- ensure_dir(subj_dir)
  outp_dir <- ensure_dir(outp_dir, create_if_not = TRUE)

  ss_file <- check_ss_exists(subj_dir, hemi, measure, fs_template)

  # Numeric input
  if (verbose) cli::cli_progress_step('Check settings and prepare environment', spinner=TRUE)
  
  check_numeric_param(fwhm, lower = 1, upper = 30)

  n_cores <- check_common_args(seed = seed, chunk_size = chunk_size,
    n_cores = n_cores, verbose = verbose)

  old_opts <- prepare_session(seed)
  on.exit(options(old_opts), add = TRUE)

  if (verbose) cli::cli_process_done()

  # Read phenotype data (if not already loaded) ================================
  
  if (verbose) cli::cli_progress_step('Load and transform phenotype', spinner=TRUE)

  if (is.character(pheno)) pheno <- read_pheno_file(pheno)

  # Check that "folder_id" and all variables specified in the formula are
  # present in the data
  check_data_frame(pheno, folder_id, formula)

  if (verbose) cli::cli_progress_done()
  
  vw_message(" * Phenotype dimensions:
             {.val2 { nrow(pheno) }} x {.val2 { ncol(pheno) }}.", verbose = verbose)
  
  folder_ids <- pheno[, folder_id, drop=TRUE] # ensure this is always a character vector 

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
    apply_cortical_mask = apply_cortical_mask,
    chunk_size = chunk_size, verbose = verbose)

  good_verts <- verts$good_verts
  chunk_seq <- verts$chunk_seq

  # Ensure phenotype and ss row order matches ==================================
  pheno <- match_rows(ss_file = ss$bk, pheno = pheno, folder_ids = folder_ids)


  # Unpack model ===============================================================
  vw_message("Local summary stats extraction", type='step', verbose = verbose)

  if (verbose) cli::cli_progress_step(
    'Collect "static" (i.e. not vertex-dependent) site stats', spinner=TRUE)

  # Get design matrix (p x p)
  X <- unpack_formula(formula, pheno, return_X = TRUE)

  # Number of terms
  p <- ncol(X)
  # Number of observations
  n_obs = nrow(pheno)

  # Collect "static" i.e. not vertex dependent site info
  site_info <- list(
    # Number of participants
    n_obs = n_obs,
    # Model
    terms = colnames(X), # dim: p
    XtX = crossprod(X),  # dim: p x p
    # Note, only in models without intercept this is != XtX[,1]
    X1 = drop(crossprod(X, rep(1, n_obs))), # dim: p 
    fs_template = fs_template,
    # Effective number of vertices that were computed
    n_good_vx = length(good_verts),
    date_created = format(Sys.time(), "%d-%m-%Y %H:%M"),
    verywise_version = as.character(utils::packageVersion("verywise"))
  )

  if (verbose) cli::cli_progress_done()

  # Prepare FBM output =========================================================
  
  # Number of vertices
  vw_n <- verts$n_verts

  result_path <- file.path(outp_dir, paste(site_name, hemi, measure, sep = "."))

  # Temporary output matrices
  res_bk_names <- c("XtY", "psumsY") # 1tY and YtY
  res_bk_paths <- build_output_bks(result_path, res_bk_names = res_bk_names,
                                   verbose = verbose)

  fbm_precision <- "float" # single precision – 32 bits

  XtY <- bigstatsr::FBM(p, vw_n, init = 0, type = fbm_precision,
                        backingfile = res_bk_paths["XtY"]) 
  psumsY <- bigstatsr::FBM(2, vw_n, init = 0, type = fbm_precision,
                        backingfile = res_bk_paths["psumsY"])
  

  # Parallel analyses ==========================================================
 
  if (verbose) {
    cli::cli_progress_step('Collect vertex-dependent site stats... this may take some time', 
    spinner=TRUE)
  }

  with_parallel(n_cores = n_cores, 
    seed = seed,
    verbose = verbose, 
    expr = {
      foreach::foreach(chunk = chunk_seq, 
        .packages = c("bigstatsr"), 
        .export = c("compute_site_moments", "X")
                   # "init_progress_tracker", "update_progress_tracker")
    ) %dopar% { # Only parallel if n_cores > 1

      # Progress updates
      # progress_tracker <- init_progress_tracker(chunk, chunk_seq, verbose=TRUE)

      ss_chunk <- ss[, chunk]

      chunk_out <- compute_site_moments(X, ss_chunk)
      
      # Write results to their respective FBM
      XtY[, chunk] <- chunk_out$XtY
      psumsY[, chunk] <- chunk_out$psumsY
    } 
  })

  if (verbose) cli::cli_progress_done()
  
  # Write output to outp_dir
  saveRDS(site_info, paste0(result_path,'.static.rds'))
  XtY$save()
  psumsY$save()

  vw_message("Done! :)", type='step', verbose = verbose)

  return(c(site_info, XtY = XtY, psumsY = psumsY))
}


#' @title Compress a site's results into a tar.gz archive
#'
#' @description
#' Creates a gzip-compressed tar archive containing a sufficient statistics
#' from the local site. The archive is written to the output directory and 
#' can be safely shared among insititutions
#'
#' @param outp_dir Character scalar. Directory containing the local output files
#'   to be packaged (e.g., FBM `.rds` + `.bk` pairs and other `.rds` objects).
#' @param site_name Character scalar. Site identifier used as the archive basename
#'   (output file will be `{site_name}.tar.gz`).
#' @param then_rm_files Logical. Remove input files after compressing them? 
#'   Default: TRUE.
#'
#' @return Invisibly returns `NULL`. Called for its side effect of creating the
#'   `{site_name}.tar.gz` file.
#'
#' @examples
#' \dontrun{
#' # Suppose outp_dir contains:
#' #   XtY.rds, XtY.bk, psumsY.rds, psums.bk, static.rds
#' compress_local(outp_dir = "path/to/site_outputs", site_name = "siteA")
#' # Creates "siteA.tar.gz" in `outp_dir`.
#' }
#'
#' @author Serena Defina, 2026.
#' 
#' @export
#' 
compress_local <- function(outp_dir, site_name, then_rm_files = TRUE) {

  files_to_tar <- list.files(
    path = outp_dir,
    # Only this site's files (several sites may share an output directory)
    pattern = paste0("^", gsub("([.|()\\\\^{}+$*?\\[\\]])", "\\\\\\1", site_name),
                     "\\..*(XtY\\.rds|XtY\\.bk|psumsY\\.rds|psumsY\\.bk|static\\.rds)$"),
    full.names = FALSE)
  
  # Define the output tar path (absolute path so it's valid after setwd)
  tar_path <- file.path(normalizePath(outp_dir), paste0(site_name, ".tar.gz"))
  
  # Temporarily change working directory so files are stored without path prefixes
  old_wd <- setwd(outp_dir)
  on.exit(setwd(old_wd))
  
  # Create tar
  utils::tar(
    tarfile = tar_path,
    files = files_to_tar,
    compression = "gzip",
    tar = "internal" # cross-platform compatibility
  )

  if (then_rm_files) file.remove(files_to_tar)
    
  invisible(NULL)
}
