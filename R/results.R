#' Summarise output directory: measures × hemispheres per subdirectory
#'
#' @param outp_dir Path to the top-level output directory
#' @return Invisibly returns a named list: one element per subdir, each
#'   containing a named list of measures → character vector of hemispheres
#' 
#' @export
#' 
vw_summarize_outp_dir <- function(outp_dir) {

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
