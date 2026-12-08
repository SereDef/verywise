`%||%` <- function(x, y) if (is.null(x)) y else x


# ========================== Suggested packages ===============================

#' @title Assert that suggested packages are installed
#' @description
#' Call at the top of any function that uses packages listed in `Suggests:`.
#' Throws an informative error via `vw_error()` if any are missing,
#' naming the function that requires them so the user knows why.
#'
#' @param ... Package names as unquoted symbols or character strings.
#' @param call_fn Character string; name of the calling function shown in the
#'   error message. Defaults to the name of the immediate caller.
#'
#' @return `NULL` invisibly if all packages are available.
#'
#' @examples
#' my_function <- function() {
#'   require_packages(reticulate, bigreadr)
#'   # ... rest of function
#' }
#'
#' @keywords internal
require_packages <- function(..., call_fn = 'verywise') {
  pkgs <- as.character(substitute(list(...))[-1L])
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1L), quietly = TRUE)]

  if (length(missing)) {
    vw_error(c("The {.fn {call_fn}} function requires the {.pkg {missing}} package{?s}.",
               ">" ="Install {?it/them} with: {.code install.packages({deparse(missing)})}"))
  }

  invisible(NULL)
}


# Evaluate `expr` with a fixed random seed, then restore the caller's RNG state
# (a dependency-free version of `withr::with_seed()`)
with_seed <- function(seed, expr) {
  env <- globalenv()
  had_seed <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
  }, add = TRUE)
  set.seed(seed)
  expr
}


check_path <- function(dir_path, create_if_not = FALSE) { # file_exists = NULL

  param_name <- deparse(substitute(dir_path))

  if (param_name == "outp_dir" & is.null(dir_path)) {
    outp_dir <- file.path(getwd(), "verywise_results")
    vw_message(c("!"="output directory unspecified, which is not recommended.",
                 "i"="You can find the results at {.file {outp_dir}}"))
    dir.create(outp_dir, showWarnings = FALSE)
    return(outp_dir)
  }

  if (!dir.exists(dir_path)) {
    if (create_if_not) {
      vw_message(c("!"="`{param_name}` specified ({.file {dir_path}}) does not exist.",
                   " "= "I'll try to create it."))
      dir.create(dir_path, recursive=TRUE)
    } else {
      vw_error("`{param_name}` specified ({.file {dir_path}}) does not exist.")
    }
  }

  # Check for files inside the folder [not used in the latest version]
  # if (!is.null(file_exists)) {
  #   file_exists <- as.vector(file_exists, mode = 'character')
  #   for (f in file_exists) {
  #     file_path <- file.path(dir_path, f)
  #     if (file.exists(file_path)) return(file_path)
  #   }
  # }

  return(dir_path)
}


#' @title Delete files, ignoring the ones that are not there
#'
#' @description
#' [file.remove()] warns for every path that does not exist. The clean-up lists
#' built by [vw_cluster_files_to_remove()] are *candidates*: which of them were
#' actually produced depends on the correction methods requested, so missing
#' entries are expected rather than exceptional.
#'
#' @param paths Character vector of file paths.
#'
#' @returns Invisibly, a logical vector saying which files were removed.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_remove_files <- function(paths) {
  paths <- paths[!is.na(paths)]
  existing <- paths[file.exists(paths)]
  if (!length(existing)) return(invisible(logical(0)))
  invisible(file.remove(existing))
}
