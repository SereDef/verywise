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
#' result <- significant_cluster_stats(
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
significant_cluster_stats <- function(stat, ss_dir, res_dir, term, measure, hemi,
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

  clusters <- load.mgh(ocn_map_file)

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
