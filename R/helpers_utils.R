# =============================================================================
# Small shared utilities (suggested-package checks, seeds, directories, files)
# and the glue between pipeline steps (stack_names.txt, weight descriptions).
#
# Every analysis pipeline follows the same skeleton: validate input -> load
# phenotype -> get brain data -> select vertices -> create output containers ->
# fit models in parallel chunks -> post-process. Only the fitting step differs
# between pipelines; the other steps live in the helpers_*.R files, grouped by
# what they do, and are shared.
#
# Internal:
#   require_packages()
#   with_seed()
#   ensure_dir()
#   remove_files()
#   write_stack_names()
#   read_stack_names()
#   find_stack()
#   describe_weights()
#   defer()
#   start_pipeline()
#   check_template_terms()
#   report_dropped_obs()
#   run_chunks()
#   write_chunk_results()
#   finish_residuals()
#   write_model_summary()
# =============================================================================

#' @importFrom rlang %||%
NULL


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
#' @noRd
require_packages <- function(..., call_fn = 'verywise') {
  pkgs <- as.character(substitute(list(...))[-1L])
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1L), quietly = TRUE)]

  if (length(missing)) {
    vw_error(c(
      "The {.fn {call_fn}} function requires the {.pkg {missing}} package{?s}.",
      ">" = "Install {?it/them} with: {.code install.packages({deparse(missing)})}"
    ))
  }

  invisible(NULL)
}


# Evaluate `expr` with a fixed random seed, then restore the caller's RNG state
# (a dependency-free version of `withr::with_seed()`)
with_seed <- function(seed, expr) {
  env <- globalenv()
  had_seed <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = env, inherits = FALSE)
  }
  on.exit(
    {
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = env)
      } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
        rm(".Random.seed", envir = env)
      }
    },
    add = TRUE
  )
  set.seed(seed)
  expr
}


ensure_dir <- function(dir_path, create_if_not = FALSE) {
  # file_exists = NULL

  param_name <- deparse(substitute(dir_path))

  if (param_name == "outp_dir" & is.null(dir_path)) {
    outp_dir <- file.path(getwd(), "verywise_results")
    vw_message(c(
      "!" = "output directory unspecified, which is not recommended.",
      "i" = "You can find the results at {.file {outp_dir}}"
    ))
    dir.create(outp_dir, showWarnings = FALSE)
    return(outp_dir)
  }

  if (!dir.exists(dir_path)) {
    if (create_if_not) {
      vw_message(c(
        "!" = "`{param_name}` specified ({.file {dir_path}}) does not exist.",
        " " = "I'll try to create it."
      ))
      dir.create(dir_path, recursive = TRUE)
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
#' `file.remove()` warns for every path that does not exist. The clean-up lists
#' built by `list_cluster_files_to_remove()` are *candidates*: which of them were
#' actually produced depends on the correction methods requested, so missing
#' entries are expected rather than exceptional.
#'
#' @param paths Character vector of file paths.
#'
#' @returns Invisibly, a logical vector saying which files were removed.
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
remove_files <- function(paths) {
  paths <- paths[!is.na(paths)]
  existing <- paths[file.exists(paths)]
  if (!length(existing)) {
    return(invisible(logical(0)))
  }
  invisible(file.remove(existing))
}


# ============================== Pipeline glue ================================

write_stack_names <- function(fixed_terms, outp_dir) {
  stack_ids <- data.frame(
    "stack_number" = seq_along(fixed_terms),
    "stack_name" = as.character(fixed_terms),
    stringsAsFactors = FALSE
  )

  stack_file <- file.path(outp_dir, "stack_names.txt")

  if (file.exists(stack_file)) {
    # Read existing file
    existing_stack_ids <- read_stack_names(outp_dir)
    # Compare with new stacks
    if (!identical(existing_stack_ids, stack_ids)) {
      vw_error(c(
        "x" = "{.path {outp_dir}} already has a {.file stack_names.txt} file,
               with other terms than the model formula.",
        "i" = "Results are never overwritten by mistake: use a different
               output directory for each model.",
        ">" = "If you meant to overwrite them, delete the existing
               {.file stack_names.txt} file first."
      ))
    }
  } else {
    # Write it
    utils::write.table(stack_ids, stack_file, sep = "\t", row.names = FALSE)
  }
}


#' Find the stack of a model term in a results directory
#'
#' Every pipeline writes the model terms, in order, to `stack_names.txt`: the
#' maps of term `k` are named `<hemi>.<measure>.stack<k>.*`.
#'
#' @param res_dir A results directory.
#' @param term Name of a model term, as in `stack_names.txt`.
#'
#' @returns `read_stack_names()`: the `data.frame` in `stack_names.txt`, with
#'   columns `stack_number` and `stack_name`. `find_stack()`: the stack of
#'   `term`, e.g. `"stack2"`.
#'
#' @noRd
read_stack_names <- function(res_dir, call = rlang::caller_env()) {
  stack_file <- file.path(res_dir, "stack_names.txt")
  if (!file.exists(stack_file)) {
    vw_error(
      c(
        "x" = "Cannot find {.file stack_names.txt} in {.path {res_dir}}.",
        "i" = "Is this a {.pkg verywise} results directory?"
      ),
      call = call
    )
  }
  utils::read.table(
    stack_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )
}

#' @rdname read_stack_names
#' @noRd
find_stack <- function(res_dir, term, call = rlang::caller_env()) {
  stacks <- read_stack_names(res_dir, call = call)
  if (!term %in% stacks$stack_name) {
    vw_error(
      c(
        "x" = "Term {.val {term}} is not in {.file stack_names.txt}.",
        "i" = "Available terms: {.or {.val {stacks$stack_name}}}."
      ),
      call = call
    )
  }
  paste0("stack", stacks$stack_number[stacks$stack_name == term])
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
#' @noRd
describe_weights <- function(weights, w = NULL) {
  if (is.null(weights)) {
    return("none")
  }

  desc <- if (is.character(weights)) {
    paste0("column '", weights, "'")
  } else {
    paste0(
      "numeric vector (",
      length(weights),
      " value",
      if (length(weights) == 1) "" else "s",
      ")"
    )
  }

  w <- suppressWarnings(as.numeric(w))
  w <- w[is.finite(w)]

  if (!length(w)) {
    return(desc)
  }

  paste0(
    desc,
    ", sum = ",
    signif(sum(w), 6),
    ", range = [",
    signif(min(w), 4),
    ", ",
    signif(max(w), 4),
    "]"
  )
}


#' Run `expr` when the function that called the caller exits
#'
#' Like `on.exit(expr, add = TRUE)`, but registered in `envir`, so that a
#' helper can schedule clean-up for the pipeline that called it.
#'
#' @noRd
defer <- function(expr, envir = parent.frame()) {
  thunk <- as.call(list(function() expr))
  do.call(base::on.exit, list(thunk, add = TRUE, after = TRUE), envir = envir)
}


#' Validate the common input of a pipeline and prepare the session
#'
#' The "User input validation and set-up" step shared by the FreeSurfer
#' pipelines: checks the paths, finds an existing super-subject file, validates
#' the multiple testing settings and the common numeric arguments, and sets
#' the session options (restored when the pipeline in `env` exits).
#'
#' @returns A `list` with the validated `subj_dir`, `outp_dir`, `ss_file`
#'   (`NULL` if the super-subject still has to be built), `mtc`,
#'   `tfce_control`, `n_cores`, and the `start_time` of the run.
#'
#' @noRd
start_pipeline <- function(
  call_fn,
  subj_dir,
  outp_dir,
  hemi,
  measure,
  fs_template,
  mtc,
  tfce_control = NULL,
  seed,
  chunk_size,
  n_cores,
  fwhm,
  mcz_thr,
  cwp_thr,
  FS_HOME,
  verbose = TRUE,
  env = parent.frame()
) {
  vw_message(
    "User input validation and set-up",
    type = 'step',
    verbose = verbose
  )

  if (verbose) {
    cli::cli_progress_step('Input and output paths', spinner = TRUE)
  }

  subj_dir <- ensure_dir(subj_dir)
  outp_dir <- ensure_dir(outp_dir, create_if_not = TRUE)

  ss_file <- check_ss_exists(subj_dir, hemi, measure, fs_template)

  if (verbose) {
    cli::cli_progress_step(
      'Check settings and prepare environment',
      spinner = TRUE
    )
  }

  mtc <- check_mtc(mtc, call_fn = call_fn)

  if ("tfce" %in% mtc) {
    tfce_control <- check_tfce_control(
      tfce_control,
      fs_template = fs_template,
      hemi = hemi,
      FS_HOME = FS_HOME,
      verbose = verbose,
      call_fn = call_fn
    )
  }

  n_cores <- check_common_args(
    seed = seed,
    chunk_size = chunk_size,
    n_cores = n_cores,
    mtc = mtc,
    fwhm = fwhm,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    FS_HOME = FS_HOME,
    verbose = verbose
  )

  if (verbose) {
    cli::cli_progress_done()
  }

  old_opts <- prepare_session(seed)
  defer(options(old_opts), envir = env)

  list(
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    ss_file = ss_file,
    mtc = mtc,
    tfce_control = tfce_control,
    n_cores = n_cores,
    start_time = Sys.time()
  )
}


#' Stop if a precompiled model has other terms than the formula
#' @noRd
check_template_terms <- function(template_terms, fixed_terms) {
  if (!identical(template_terms, fixed_terms)) {
    vw_error(c(
      "x" = "Unexpected model terms: {.val {template_terms}}.",
      "i" = "Expected: {.val {fixed_terms}}."
    ))
  }
  invisible(TRUE)
}


#' Report observations dropped because of missing values in the model
#' @noRd
report_dropped_obs <- function(n_obs, n_obs_effective, verbose = TRUE) {
  if (n_obs_effective < n_obs) {
    vw_message(
      c(
        "!" = "{.warn {n_obs - n_obs_effective}} observation{?s} dropped
                        due to missing values in the model variables."
      ),
      verbose = verbose
    )
  }
  invisible(NULL)
}


#' Fit every chunk of vertices, in parallel when `n_cores > 1`
#'
#' Runs `chunk_fun(chunk)` for each element of `chunk_seq`, which writes its
#' results into the output FBMs (so nothing is returned). Progress is reported
#' in `progress_file`, which is removed when the fitting is done.
#'
#' @param label What is being fitted, for the progress message (e.g.
#'   `"linear models"`).
#' @param packages Packages to load on the workers.
#'
#' @noRd
run_chunks <- function(
  chunk_seq,
  chunk_fun,
  label,
  progress_file,
  n_cores,
  seed,
  packages = "bigstatsr",
  verbose = TRUE
) {
  on.exit(
    if (file.exists(progress_file)) file.remove(progress_file),
    add = TRUE
  )

  if (verbose) {
    cli::cli_progress_step(
      "Fitting {label}... this may take some time",
      spinner = TRUE
    )
    vw_message(c(
      "i" = "Check the {.file {basename(progress_file)}} file for updates."
    ))
  }

  with_parallel(n_cores = n_cores, seed = seed, verbose = verbose, expr = {
    foreach::foreach(chunk = chunk_seq, .packages = packages) %dopar%
      {
        chunk_fun(chunk)
        NULL
      }
  })

  if (verbose) {
    cli::cli_progress_done()
  }

  invisible(NULL)
}


#' Write the statistics of some vertices into the output FBMs
#'
#' @param out The output FBMs, see `build_output_fbms()`.
#' @param cols Vertex (column) indices.
#' @param stats A `list` of statistics with one column per vertex in `cols`,
#'   named as the FBMs in `out`.
#'
#' @noRd
write_chunk_results <- function(out, cols, stats) {
  out$coef[, cols] <- stats$coef
  out$se[, cols] <- stats$se
  out$p[, cols] <- stats$p # -log10 transformed later
  out$mfit[, cols] <- stats$mfit
  if (!is.null(out[["resid"]])) {
    out$resid[, cols] <- stats$resid
  }
  if (!is.null(out[["cov"]])) {
    out$cov[, cols] <- stats$cov
  }
  invisible(NULL)
}


#' Remove the residual map, and keep the residual matrix if asked to
#'
#' The `residuals.mgh` map is only needed to estimate the smoothness for the
#' cluster-wise correction, so it is removed afterwards. With
#' `save_residuals = TRUE` the residual FBM is kept (with its `.rds` file).
#'
#' @noRd
finish_residuals <- function(out, result_path, save_residuals, verbose = TRUE) {
  remove_files(paste(result_path, "residuals.mgh", sep = "."))
  if (save_residuals) {
    out$resid$save()
    vw_message(
      "Residual matrix saved to {.file {out$resid$rds}}",
      verbose = verbose,
      type = 'note'
    )
  }
  invisible(NULL)
}


#' Write the summary of a run to a yaml file
#'
#' Writes `fields` followed by what every summary records: the random seed,
#' the date, the computation time (when `start_time` is given) and the versions
#' of `packages`.
#'
#' @noRd
write_model_summary <- function(
  file,
  fields,
  seed,
  start_time = NULL,
  packages = "verywise",
  pipeline = NULL
) {
  common <- list(
    random_seed = as.integer(seed),
    date = as.character(Sys.Date())
  )
  if (!is.null(start_time)) {
    common$computation_time_min <- difftime(
      Sys.time(),
      start_time,
      units = "mins"
    )
  }
  versions <- lapply(packages, \(p) as.character(utils::packageVersion(p)))
  names(versions) <- paste0(packages, "_version")

  # First, so that a reader (and `summarize_results()`) knows how to read the
  # rest
  yaml::write_yaml(
    c(
      if (!is.null(pipeline)) list(pipeline = pipeline),
      fields,
      common,
      versions
    ),
    file = file,
    column.major = FALSE
  )
}
