# =============================================================================
# File-backed matrix (FBM) helpers: flag vertex columns that are empty or
# missing, and create the output FBMs of a pipeline.
#
# Internal:
#   flag_cols_with_zero()
#   flag_fbm_cols()
#   flag_cols_with_na()
#   build_output_bks()
#   build_output_fbm()
#   build_output_fbms()
# =============================================================================

#' @title Check if any elements are 0 in FBM
#'
#' @description
#' Check if any row elements in a FBM are 0. This is used to clean up the
#' super-subject matrix in \code{\link{mask_cortex}}.
#'
#' @param X : the file-backed matrix (FBM) object
#' @param n_cores : (default = 1) number of cores for parellalization
#' @param row.ind : indicator for rows
#' @param col.ind : indicator for columns
#' @param row.mask : (default = NULL) specify a subset of rows
#' @param col.mask : (default = NULL) specify a subset of columns
#' @param verbose : (default = TRUE)
#'
#' @importFrom bigstatsr rows_along
#' @importFrom bigstatsr cols_along
#' @importFrom bigstatsr big_apply
#'
#' @author Serena Defina, 2024.
#'
#' @return A (large) logical vector for where cols contained any 0s.
#'
flag_cols_with_zero <- function(X, n_cores = 1,
                          row.ind = bigstatsr::rows_along(X),
                          col.ind = bigstatsr::cols_along(X),
                          row.mask = NULL, col.mask = NULL,
                          verbose = FALSE) {

  flag_fbm_cols(X,
    flag_fun = function(q) any(q == 0e-5, na.rm = TRUE),
    reason = c("that contained 0 values.",
               "These may be located at the edge of the cortical map and are potentially  problematic."),
    n_cores = n_cores, row.ind = row.ind, col.ind = col.ind,
    row.mask = row.mask, col.mask = col.mask, verbose = verbose)
}


#' @title Flag FBM columns that satisfy a condition
#'
#' @description
#' Shared engine of [flag_cols_with_zero()] and [flag_cols_with_na()]: applies
#' `flag_fun` to each (optionally sub-selected) column of a file-backed matrix,
#' in memory-safe blocks, and reports how many columns were flagged.
#'
#' @param X The file-backed matrix (FBM) object.
#' @param flag_fun A function taking one column (numeric vector) and returning a
#'   single logical: `TRUE` means "flag this column".
#' @param reason Character vector describing why columns are flagged, used to
#'   build the message. The first element completes the sentence
#'   "Ignoring N vertices (x%) ..."; further elements are printed underneath.
#' @param n_cores Number of cores for parallelization (default = 1).
#' @param row.ind,col.ind Indicators for rows / columns.
#' @param row.mask,col.mask Optional sub-selection of rows / columns.
#' @param verbose Logical (default = `FALSE`).
#'
#' @return A (large) logical vector, `TRUE` where the column was flagged.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
flag_fbm_cols <- function(X, flag_fun, reason,
                          n_cores = 1,
                          row.ind = bigstatsr::rows_along(X),
                          col.ind = bigstatsr::cols_along(X),
                          row.mask = NULL, col.mask = NULL,
                          verbose = FALSE) {
  # Any sub-selection?
  if (is.numeric(row.mask)) row.mask <- as.logical(row.mask)
  if (is.numeric(col.mask)) col.mask <- as.logical(col.mask)
  if (!is.null(row.mask)) row.ind <- row.ind[row.mask]
  if (!is.null(col.mask)) col.ind <- col.ind[col.mask]

  problem_verts <- bigstatsr::big_apply(X,
                                        a.FUN = function(X, ind, row.ind) {
                                          apply(X[row.ind, ind, drop = FALSE], 2,
                                                flag_fun)
                                        },
                                        a.combine = "c",
                                        ncores = n_cores,
                                        ind = col.ind,
                                        row.ind = row.ind)

  problem_count <- sum(problem_verts, na.rm = TRUE)

  if (problem_count > 0) {
    pretty_problem_count <- format(problem_count, big.mark = ",", scientific = FALSE)
    problem_percent <- round(problem_count / X$ncol * 100)
    msg <- c("!" = paste("Ignoring {.warn {pretty_problem_count}} vertices",
                         "({problem_percent}%)", reason[1]))
    if (length(reason) > 1) {
      msg <- c(msg, stats::setNames(reason[-1], rep(" ", length(reason) - 1)))
    }
    vw_message(msg, verbose = verbose)
  }

  return(problem_verts)
}


#' @title Check if any elements are NA in FBM
#'
#' @description
#' Check if any row elements in a FBM are NA. This is used to clean up the
#' effect sizes vectors before running a meta-analysis. 
#'
#' @param X : the file-backed matrix (FBM) object
#' @param n_cores : (default = 1) number of cores for parellalization
#' @param row.ind : indicator for rows
#' @param col.ind : indicator for columns
#' @param row.mask : (default = NULL) specify a subset of rows
#' @param col.mask : (default = NULL) specify a subset of columns
#' @param verbose : (default = TRUE)
#'
#' @importFrom bigstatsr rows_along
#' @importFrom bigstatsr cols_along
#' @importFrom bigstatsr big_apply
#'
#' @author Serena Defina, 2026.
#'
#' @return A (large) logical vector for where a column contained at least 2 observed values.
#'
flag_cols_with_na <- function(X, n_cores = 1,
                          row.ind = bigstatsr::rows_along(X),
                          col.ind = bigstatsr::cols_along(X),
                          row.mask = NULL, col.mask = NULL,
                          verbose = FALSE) {

  flag_fbm_cols(X,
    flag_fun = function(q) sum(!is.na(q)) < 2,
    reason = c("with <2 study estimates.",
               "For these, no meaningful meta-analytical estimate can be computed."),
    n_cores = n_cores, row.ind = row.ind, col.ind = col.ind,
    row.mask = row.mask, col.mask = col.mask, verbose = verbose)
}


#' @title Generate a set of backing file (bk) names
#' @keywords internal
build_output_bks <- function(result_path, res_bk_names, verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Generate file-backed output containers', spinner=TRUE)

  res_bk_paths <- paste(result_path, res_bk_names, sep = ".")

  # Note: always remove backing files if they already exist
  res_bk_files <- paste0(res_bk_paths, ".bk")

  if (any(file.exists(res_bk_files))) {
    vw_message("! overwriting existing results backing files.", verbose = verbose)
    file.remove(res_bk_files[file.exists(res_bk_files)])
  }
  names(res_bk_paths) <- res_bk_names

  return(res_bk_paths)
}


#' @title Generate a set of backing file (bk) names
#' @keywords internal
build_output_fbm <- function(result_path, type, nrow, ncol, precision = 'float', verbose = FALSE) {

  if (verbose) cli::cli_progress_step('Generate file-backed output containers', spinner=TRUE)
  
  # Containers holding p-values start at 1 (= not significant), while cluster
  # numbers and residuals start at 0 (0 = "not in any cluster"). Anything else
  # starts missing, so that vertices which were never fitted stay
  # distinguishable from fitted ones.
  pval_types <- c("p", "meta.p",
                  "tfce_p", "maxt_p")              # permutation FWE maps
  zero_types <- c("resid",
                  unname(MTC_CLUST_NAMES),         # "mcz_clust", "rft_clust"
                  "tfce_clust")

  init <- if (type %in% pval_types) {
    1
  } else if (type %in% zero_types) {
    0
  } else {
    NA_real_
  }

  res_bk_path <- paste(result_path, type, sep = ".")

  # Always remove backing files if they already exist
  res_bk_file <- paste0(res_bk_path, ".bk")

  if (file.exists(res_bk_file)) file.remove(res_bk_file)
  
  bigstatsr::FBM(nrow = nrow, ncol = ncol, init = init, type = precision, backingfile = res_bk_path)
  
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
build_output_fbms <- function(result_path, n_terms, n_verts, n_resid,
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
