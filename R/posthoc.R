# =============================================================================
# Inspect results after a run: per-subject statistics in significant clusters,
# an overview of what an output directory contains, and moving result files.
#
# Exported:
#   extract_cluster_stats()
#   summarize_results()
#   move_result_files()
# =============================================================================

#' @title
#' Calculate Significant Cluster Statistics
#'
#' @description
#' This function computes statistics (mean or median) for significant clusters based on 
#' the supersubject data and results directories. It retrieves the clusters from an MGH file, 
#' extracts relevant measurements for each cluster, and computes either the mean or median 
#' for each subject in the supersubject data.
#'
#' @param stat A character string specifying the statistic to compute. Either "mean" or "median".
#' @param ss_dir A character string indicating the directory containing the super-subject data matrix.
#' @param res_dir A character string indicating the directory containing the result data, 
#'   including the stack information and the significant clusters.
#' @param term A character string indicating the term or "stack name" to find in the stack file.
#' @param measure A character string indicating the measure used (e.g., "thickness", "volume").
#' @param hemi A character string indicating the hemisphere. One of "lh" for left hemisphere 
#'   or "rh" for right hemisphere.
#' @param mtc Which multiple testing correction produced the clusters: `"mcz"`
#'   (Monte Carlo simulation, default), `"rft"` (random field theory) or
#'   `"tfce"`.
#' @param mcz_thr The cluster-forming threshold used in the analysis (ignored
#'   for `"tfce"`). Default: `30`.
#'
#' @return A data frame with the computed statistics for each cluster and subject. The data frame 
#'   contains one column for each computed statistic, indexed by the subject's folder ID.
#'
#' @examplesIf dir.exists("path/to/ss_dir")
#' result <- extract_cluster_stats(
#'   stat = "mean", 
#'   ss_dir = "path/to/ss_dir", 
#'   res_dir = "path/to/res_dir", 
#'   term = "age", 
#'   measure = "thickness", 
#'   hemi = "lh"
#' )
#'
#' @export
#' 
extract_cluster_stats <- function(stat, ss_dir, res_dir, term, measure, hemi,
                                      mtc = c("mcz", "rft", "tfce"),
                                      mcz_thr = 30) {
  # Match mesh arguments
  hemi <- match.arg(hemi, c("lh", "rh"))
  stat <- match.arg(stat, c('mean','median'))
  mtc <- match.arg(mtc)

  # Validate paths
  if (!dir.exists(res_dir))
    vw_error("Results directory does not exist: {.path {res_dir}}")
  if (!dir.exists(ss_dir))
    vw_error("Super-subject directory does not exist: {.path {ss_dir}}")

  # Find term stack index
  stack_file <- file.path(res_dir, "stack_names.txt")
  if (!file.exists(stack_file)) {
    vw_error(c("Cannot find {.file stack_names.txt} in {.path {res_dir}}.",
               "i" = "Results folder is incorrect or corrupted."))
  }
  # Read existing file
  stack_ids <- utils::read.table(stack_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (!term %in% stack_ids$stack_name) {
    vw_error("Term {.val {term}} not found in {.file stack_names.txt}.")
  }
  # Extract stack
  stack <- paste0('stack', stack_ids[ stack_ids$stack_name == term, 'stack_number'])

  # Cluster map written by the requested correction. The sign of the test is
  # not fixed (it is "abs" by default), so it is matched rather than assumed
  map_prefix <- paste(hemi, measure, stack, sep = ".")
  map_pattern <- if (mtc == "tfce") {
    paste0("^", map_prefix, "\\.tfce\\.sig\\.ocn\\.mgh$")
  } else {
    paste0("^", map_prefix, "\\.", MTC_FILE_INFIX[[mtc]], "\\.th", mcz_thr,
           "\\.[a-z]+\\.sig\\.ocn\\.mgh$")
  }
  ocn_map_file <- list.files(res_dir, pattern = map_pattern, full.names = TRUE)

  if (length(ocn_map_file) != 1L) {
    vw_error(c("Could not find a unique {.val {mtc}} cluster map for term
                {.val {term}} in {.path {res_dir}}.",
               "i" = "Looked for files matching {.code {map_pattern}}
                      ({length(ocn_map_file)} found)."))
  }

  clusters <- load_mgh(ocn_map_file)

  if (max(clusters) == 0) {
    vw_message(c("i" = "No significant clusters found."))
    return(NULL)
  }

  vw_message(table(clusters), type='table')

  # The super-subject matrix can be stored at any template resolution
  ss_file <- list.files(ss_dir, full.names = TRUE,
    pattern = paste0("^", hemi, "\\.", measure, "\\.fsaverage\\d*\\.supersubject\\.rds$"))
  if (length(ss_file) != 1L) {
    vw_error("Could not find a unique {hemi} {measure} super-subject file in
              {.path {ss_dir}} ({length(ss_file)} found).")
  }
  ss <- bigstatsr::big_attach(ss_file)

  rownames_file <- file.path(ss_dir, paste(hemi, measure, 'ss.rownames.csv', sep='.'))
  ss_rownames <- scan(file = rownames_file, what = character(), sep = "\n", quiet = TRUE)

  output <- data.frame('folder_id' = ss_rownames)

  for (cluster in seq_len(max(clusters))) {
    mask <- clusters == cluster
    ss_subset <- ss[, mask, drop = FALSE]
    if (stat == 'mean') {
      med_meas <- rowMeans(ss_subset)
    } else {
      med_meas <- apply(ss_subset, 1, stats::median)
    }
    output[paste(stat, hemi, measure, stack, paste0('cluster', cluster), sep='_')] <- med_meas
  }

  return(output)
}


#' Summarise output directory: measures × hemispheres per subdirectory
#'
#' @param outp_dir Path to the top-level output directory
#' @return Invisibly returns a named list: one element per subdir, each
#'   containing a named list of measures → character vector of hemispheres
#' 
#' @export
#' 
summarize_results <- function(outp_dir) {

  files <- list.files(outp_dir, recursive = TRUE)

  # Parse only files matching {subdir}/{hemi}.{measure}.* 
  parsed <- regmatches(files, 
    regexec('^(?:([^/]+)/)?([lr]h)\\.([^.]+)\\.', files, perl = TRUE))
  parsed <- Filter(function(x) length(x) == 4L, parsed)

  if (!length(parsed)) {
    vw_message('! No matching files found in: {.file {outp_dir}}')
    return(invisible(NULL))
  }

  df <- data.frame(
    subdir = vapply(parsed, function(x) if (nzchar(x[2])) x[2] else basename(outp_dir), character(1)),
    hemi = vapply(parsed, `[[`, character(1), 3L),
    measure = vapply(parsed, `[[`, character(1), 4L),
    stringsAsFactors = FALSE)

  # Build result: named list[subdir] -> named list[measure] -> hemi vector
  result <- lapply(
    split(df, df$subdir),
    function(d) lapply(
      split(d, d$measure),
      function(m) sort(unique(m$hemi))
    )
  )

  cli::cli_rule()
  vw_message('Results directory: {.file {outp_dir}}')
  cli::cli_rule()

  for (subdir in names(result)) {
    vw_message('{.strong {subdir}}')
    measures <- result[[subdir]]

    # compute max measure name width for alignment
    max_w <- max(nchar(measures))

    for (measure in names(measures)) {
      hemis <- measures[[measure]]
      hemi_str <- paste(
        ifelse(hemis == 'lh', cli::col_blue('[lh]'), cli::col_red('[rh]')),
        collapse = '  '
      )
      n_space <- 12 - cli::ansi_nchar(measure, type = 'width')
      filler  <- strrep('\u00a0', max(n_space, 1))
      vw_message(c('*' = '{measure}{filler}{hemi_str}'))
    }
    cat('\n')
  }

  invisible(result)
}


#' @title
#' Move key result files from one directory to another (for sharing and visualization)
#'
#' @description
#' The function searches through a \code{verywise} results directory for all files
#' needed for visualization: i.e. clusters, coefficient maps, and "stack names".
#' It then copies them to a destination directory while preserving any
#' sub-directory structure in the source results folder.
#'
#' @param from_dir Character string indicating the path to the "source" results
#'   directory (i.e. \code{outp_dir} in the analysis call)
#' @param to_dir Character string indicating the path to the directory where
#'   matching files will be copied.
#'   Note: any required sub-directories will be created automatically.
#'
#' @details
#' Files are matched using these regular expression patterns:
#' \itemize{
#'   \item \code{"[a-z]{1}h.[a-z]+.stack[0-9]{1,2}.(cache|grf).th[0-9]+.[a-z]+.sig.ocn.mgh"}:
#'         cluster files, from either cluster-wise correction method
#'         (\code{cache} = Monte Carlo, \code{grf} = random field theory)
#'   \item \code{"[a-z]{1}h.[a-z]+.stack[0-9]{1,2}.coef.mgh"}:
#'         coefficient (beta) maps
#'   \item \code{"stack_names.txt"}:
#'         stack names
#' }
#'
#' @return Invisibly returns a logical vector indicating whether each file was
#'   successfully copied.
#'   Side effects: \code{.mgh} files are copied to \code{to_dir}.
#'
#' @examples
#' \dontrun{
#' # Move matching files from "results" to "plots"
#' move_result_files("path/to/results", "path/to/plots")
#' }
#'
#' @export
#'
move_result_files <- function(from_dir, to_dir){

  # Fetch all files inside the folder
  all_files <- list.files(from_dir, recursive = TRUE)

  # Match only necessary files for plotting
  # NOTE: the cluster files carry a method infix (`cache` for Monte Carlo,
  # `grf` for random field theory) and the threshold they were built at, so
  # both are matched loosely rather than hard-coded to `cache.th30.abs`.
  match_files <- c(
    paste0("[a-z]{1}h\\.[a-z.]+\\.stack[0-9]{1,2}\\.(",
           paste(MTC_FILE_INFIX, collapse = "|"),
           ")\\.th[0-9]+\\.[a-z]+\\.sig\\.ocn\\.mgh"), # clusters
    "[a-z]{1}h\\.[a-z.]+\\.stack[0-9]{1,2}\\.coef\\.mgh", # betas
    "stack_names\\.txt") # fixed terms names

  files_to_move <- grep(paste(match_files, collapse="|"),
                        all_files, value = TRUE)

  # Define destination paths, preserving sub-directory structure
  dest_files <- file.path(to_dir, files_to_move)

  # Create all required directories on the destination path
  dirs_needed <- unique(dirname(dest_files))
  for (dir_needed in dirs_needed){
    dir.create(dir_needed, recursive = TRUE, showWarnings = FALSE)
  }

  # Copy the files
  cp_output <- file.copy(file.path(from_dir, files_to_move), dest_files, overwrite = TRUE)

}
