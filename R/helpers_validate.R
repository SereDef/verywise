# =============================================================================
# Input validation: the check_*() functions test arguments and data and raise
# informative errors. They have no side effects.
#
# Internal:
#   check_formula()
#   check_random_effects()
#   check_measure()
#   check_common_args()
#   check_data_list()
#   check_data_frame()
#   check_cov_spec()
#   check_ss_exists()
#   check_rownames_present()
#   check_weights()
#   check_cores()
#   check_numeric_param()
#   check_mtc()
#   check_tfce_control()
#   check_lambda_grid()
#   check_lambda_search()
#   check_hemi()
#   check_mask()
# =============================================================================

check_formula <- function(
  formula,
  measure_control = TRUE,
  allow_exposure = FALSE
) {
  if (missing(formula) || !inherits(formula, "formula")) {
    vw_error(
      "{.arg formula} must be a formula, e.g. {.code vw_thickness ~ age}."
    )
  }

  # Voxel-wise pipeline: the outcome is always the first variable and it is not
  # a `vw_` surface metric
  if (!measure_control) {
    return(gsub("vw_", "", all.vars(formula)[1]))
  }

  brain <- get_brain_role(formula)

  if (brain$role == "exposure" && !allow_exposure) {
    vw_error(c(
      "x" = "The brain measure {.val {brain$var}} is on the right-hand side of
             `formula`.",
      "i" = "Brain measures as exposure are only supported by {.fn run_vw_lm}.",
      ">" = "Here, the brain measure must be the outcome, e.g.
             {.code vw_thickness ~ age + sex}."
    ))
  }

  measure <- gsub("^vw_", "", brain$var)

  check_measure(measure)

  return(measure)
}


#' Check that a mixed model formula has random effects
#'
#' The lme4-based pipelines need at least one random-effect term. Checked up
#' front, so a single-level formula fails before any brain data is loaded.
#'
#' @param formula A model formula.
#' @param call The calling frame, for the error message.
#'
#' @noRd
check_random_effects <- function(formula, call = rlang::caller_env()) {
  if (is.null(reformulas::findbars(formula))) {
    vw_error(
      c(
        "x" = "{.arg formula} has no random effects, e.g. {.code (1 | id)}.",
        "i" = "Use {.fn run_vw_lm} for single-level models."
      ),
      call = call
    )
  }
  invisible(formula)
}


check_measure <- function(
  measure,
  fs_metrics = c(
    "thickness",
    "area",
    "area.pial",
    "curv",
    "jacobian_white",
    "pial",
    "pial_lgi",
    "sulc",
    "volume",
    "w_g.pct",
    "white.H",
    "white.K"
  )
) {
  if (!measure %in% fs_metrics) {
    vw_error(c(
      "x" = "{.val {measure}} is not a brain surface measure.",
      "i" = "Use one of {.or {.val {fs_metrics}}}, e.g.
                      {.code vw_thickness ~ age}."
    ))
  }

  return(invisible(NULL))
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
#' @param mtc Multiple testing correction strategies, already resolved with
#'   [check_mtc()] by the caller. Any of `"mcz"`, `"rft"`, `"fdr"` (and
#'   `"tfce"`, which needs no validation here), see Details.
#'   Default: `"mcz"`.
#' @param fwhm Smoothing kernel full-width half-maximum, or `NULL` to skip the
#'   check (e.g. in [run_vw_meta()], where it is read from the input studies).
#' @param mcz_thr,cwp_thr Cluster-forming and cluster-wise p-value thresholds.
#' @param FS_HOME FreeSurfer home directory.
#' @param verbose Logical.
#'
#' @details
#' `mcz_thr` is validated differently depending on the method(s) requested.
#' `"mcz"` can only use the thresholds FreeSurfer ships Monte Carlo simulation
#' tables for, so it is restricted to that set. `"rft"` passes the threshold
#' straight to `mri_surfcluster --thmin` as a continuous
#' \eqn{-\log_{10}(p)} value, so any value in \[10, 50\] is allowed there.
#'
#' @returns The (possibly reduced) number of cores to use, see `check_cores()`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
check_common_args <- function(
  seed,
  chunk_size,
  n_cores,
  mtc = "fdr",
  fwhm = NULL,
  mcz_thr = 30,
  cwp_thr = 0.025,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  verbose = TRUE
) {
  check_numeric_param(seed, integer = TRUE, lower = 0)
  check_numeric_param(chunk_size, integer = TRUE, lower = 1, upper = 5000) # for memory safety

  if (any(MTC_CLUSTER_METHODS %in% mtc)) {
    if (!is.null(fwhm)) {
      check_numeric_param(fwhm, lower = 1, upper = 30)
    }
    # 0.05 is the conventional maximum, 0.025 the default (Bonferroni-corrected
    # for analysing two hemispheres), but anything stricter is valid too.
    # 0 is meaningful: `mri_surfcluster` then reports every cluster unpruned.
    check_numeric_param(cwp_thr, lower = 0, upper = 0.05)

    if ("mcz" %in% mtc) {
      # Only the thresholds FreeSurfer ships CSD tables for
      check_numeric_param(mcz_thr, set = c(13, 20, 23, 30, 33, 40))
    } else {
      # `rft` reads the threshold as a continuous -log10(p) value
      check_numeric_param(mcz_thr, lower = 10, upper = 50)
    }

    setup_freesurfer(FS_HOME, verbose = verbose)
  }

  check_cores(n_cores)
}


check_data_list <- function(data_list, folder_id, formula) {
  if (!is.list(data_list) || length(data_list) == 0) {
    vw_error("{.arg data_list} must be a non-empty list of data frames.")
  }

  data1 <- data_list[[1]]

  check_data_frame(data1, folder_id, formula)

  # TODO: check that is in "long" format ...?

  # Ensure all data.frames are equivalent to data1
  if (
    !all(vapply(
      data_list,
      function(df) {
        identical(df[, folder_id], data1[, folder_id]) &&
          identical(names(df), names(data1))
      },
      logical(1)
    ))
  ) {
    vw_error("The (imputed) datasets must have the same rows and columns.")
  }

  invisible(NULL)
}


check_data_frame <- function(data, folder_id, formula) {
  if (!inherits(data, "data.frame")) {
    vw_error("{.arg data} must be a data frame, not {.cls {class(data)}}.")
  }

  if (!(folder_id %in% names(data))) {
    vw_error("Folder ID {.val {folder_id}} not found in data.")
  }

  if (anyNA(data[[folder_id]])) {
    vw_error(
      "Folder ID {.val {folder_id}} contains missing values. This is not
              allowed, please remove any NAs."
    )
  }

  if (anyDuplicated(data[[folder_id]])) {
    vw_error(
      "Folder IDs must be unique. {.val {folder_id}} contains duplicates."
    )
  }

  # Everything except the brain measure (outcome or exposure), which is not in
  # the phenotype data
  terms <- setdiff(all.vars(formula), get_brain_role(formula)$var)
  missing_vars <- !(terms %in% names(data))

  if (any(missing_vars)) {
    vw_error(
      "Variable{?s} {.val {terms[missing_vars]}} {?is/are} specified in
              the formula but not present in the data."
    )
  }

  invisible(NULL)
}


check_cov_spec <- function(save_cov, fixed_terms) {
  if (is.null(save_cov)) {
    return(NULL)
  }

  if (length(save_cov) != 2) {
    vw_error(
      "Only one covariance can be extracted at the moment, specify 2 terms."
    )
  }
  missing_terms <- setdiff(save_cov, fixed_terms)
  if (length(missing_terms) > 0) {
    vw_error(c(
      "Term{?s} {.val {missing_terms}} not present in the model.",
      "i" = "Available terms: {.or {.val {fixed_terms}}}"
    ))
  }
  which(fixed_terms %in% save_cov)
}


check_ss_exists <- function(path, hemi, measure, fs_template = "fsaverage") {
  # First try the exact requested template
  ss_file <- paste(hemi, measure, fs_template, "supersubject.rds", sep = ".")
  ss_path <- file.path(path, ss_file)

  if (file.exists(ss_path)) {
    # Exact match - validate rownames file too
    check_rownames_present(path, ss_file)
    return(ss_file)
  }

  # Fallback: glob for any available template
  pattern <- paste0(
    "^",
    hemi,
    "\\.",
    measure,
    "\\.fsaverage[^.]*\\.supersubject\\.rds$"
  )
  hits <- list.files(path, pattern = pattern)

  if (length(hits) == 0L) {
    return(NULL)
  } # no SS at all -> build from scratch

  if (length(hits) > 1L) {
    # Pick highest resolution available
    tmpl_order <- paste0("fsaverage", c("", 6:3))
    ranks <- match(
      sub(
        "^[^.]+\\.[^.]+\\.(fsaverage[^.]*)\\.supersubject\\.rds$",
        "\\1",
        hits
      ),
      tmpl_order
    )
    hits <- hits[order(ranks, na.last = TRUE)]
  }

  found_file <- hits[1L]
  found_tmpl <- sub(
    "^[^.]+\\.[^.]+\\.(fsaverage[^.]*)\\.supersubject\\.rds$",
    "\\1",
    found_file
  )

  check_rownames_present(path, found_file)
  return(found_file) # caller gets the real filename, including real template
}


# Internal helper - avoids repeating the rownames check
check_rownames_present <- function(path, ss_file) {
  rn_file <- sub(
    "\\.fsaverage[^.]*\\.supersubject\\.rds$",
    ".ss.rownames.csv",
    ss_file
  )
  rn_path <- file.path(path, rn_file)
  if (!file.exists(rn_path)) {
    vw_error(c(
      "x" = "Super-subject file {.err {ss_file}} found in {.file {path}} but its `.ss.rownames.csv` is missing.",
      ">" = "Re-run build_supersubject() with save_rds = TRUE to regenerate it."
    ))
  }
  invisible(TRUE)
}


check_weights <- function(weights, data1) {
  if (is.null(weights)) {
    return(invisible(NULL))
  }

  if (is.character(weights) && length(weights) == 1) {
    if (weights %in% names(data1)) {
      return(invisible(NULL))
    }
    vw_error("Weights column {.val {weights}} is not in the phenotype data.")
  }

  if (is.numeric(weights)) {
    if (length(weights) == nrow(data1)) {
      return(invisible(NULL))
    }
    vw_error(
      "{.arg weights} must have one value per row of the phenotype
              data ({.val {nrow(data1)}}), not {.val {length(weights)}}."
    )
  }

  vw_error(
    "{.arg weights} must be a column name or a numeric vector, not
            {.cls {class(weights)}}."
  )
}


check_cores <- function(n_cores) {
  n_cores <- as.integer(n_cores)
  avail_cores <- parallelly::availableCores()
  avail_connections <- parallelly::freeConnections()

  if (n_cores < 1) {
    vw_error("`n_cores` should be an integer that is 1 or higher.")
  }

  if (n_cores > avail_cores) {
    vw_message(
      c(
        "!" = "You requested {n_cores} cores but only {avail_cores} are available.",
        " " = "Resetting `n_cores` to {.val {avail_cores-1}}."
      ),
      verbose = TRUE
    )
    n_cores <- as.integer(avail_cores - 1)
  }

  if (n_cores > avail_connections) {
    vw_message(
      c(
        "!" = "{n_cores} cores exceeds R limit of {avail_connections} free connections for user operations.",
        " " = "Reducing the number of parallel processes to {.val {avail_connections-1}}."
      ),
      verbose = TRUE
    )
    n_cores <- as.integer(min(n_cores, parallelly::freeConnections() - 1))
  }

  return(n_cores)
}


check_numeric_param <- function(
  param,
  lower = -Inf,
  upper = Inf,
  integer = FALSE,
  set = NULL
) {
  param_name <- deparse(substitute(param))

  if (!is.numeric(param) || length(param) != 1 || is.na(param)) {
    cli::cli_abort("{.strong {param_name}} must be a single numeric value.")
  }
  if (integer && (param %% 1 != 0)) {
    cli::cli_abort("{.strong {param_name}} must be an integer.")
  }
  if (param < lower || param > upper) {
    cli::cli_abort(
      "{.strong {param_name}} must be between:
       {.val {lower}} and {.val {upper}}."
    )
  }
  if (!is.null(set) && !param %in% set) {
    cli::cli_abort("{.strong {param_name}} must be one of: {.or {.val {set}}}.")
  }
}


#' @title Validate the multiple testing correction strategy
#'
#' @description
#' Resolves and validates the `mtc` argument of the `run_*` functions. Unlike a
#' plain [match.arg()], `mtc` may name **several** strategies, so that a single
#' run can produce e.g. both FDR-adjusted p-values and cluster-wise corrected
#' maps (`mtc = c("mcz", "rft")`).
#'
#' @param mtc Character vector of correction strategies. Any of:
#'   \itemize{
#'     \item `"fdr"` - Benjamini-Hochberg false discovery rate (vertex-wise),
#'     \item `"mcz"` - FreeSurfer Monte Carlo cluster correction (cluster-wise
#'       FWE, requires the pre-computed CSD tables, i.e. `fsaverage` only),
#'     \item `"rft"` - Gaussian random field theory cluster correction
#'       (cluster-wise FWE, works at any `fs_template`),
#'     \item `"tfce"` - threshold-free cluster enhancement (vertex-wise FWE,
#'       permutation based; only available in the single-level pipelines).
#'   }
#' @param call_fn Character string naming the calling function. It selects both
#'   the name used in the error message *and* whether `"tfce"` is accepted,
#'   looked up in `MTC_TFCE_SUPPORT`. Deriving the two from one argument means
#'   they cannot disagree, and that the reason a pipeline refuses `"tfce"` is
#'   recorded in one place rather than at each call site. A `call_fn` that is
#'   not registered there is an error.
#'
#' @section Multiple testing correction:
#'
#' Not every pipeline supports every strategy:
#'
#' | **function** | **model** | **`mtc` options** | **default** |
#' |---|---|---|---|
#' | [run_vw_lm()] | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
#' | [run_vw_fastlmm()] | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
#' | [run_vw_lmm()] | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
#' | [run_vw_slowlmm()] | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
#' | [run_vw_meta()] | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
#' | [run_vw_fed_aggr()] | federated / distributed linear mixed model | `"fdr"`, and `"mcz"`/`"rft"` with a supplied `fwhm` | `"fdr"` |
#' | [run_voxw_lmm()] | voxel-wise linear mixed model | `"fdr"` only, not configurable | `"fdr"` |
#'
#' `mtc` accepts a **vector**, so several strategies can be combined in one
#' run (e.g. `mtc = c("mcz", "rft")`); each writes its own output maps.
#'
#' \strong{Why only some pipelines offer `"tfce"`.} It needs a permutation
#' null, i.e. the whole statistic map refitted hundreds of times, which is only
#' affordable where the model is solved in closed form and vectorized over
#' vertices: [run_vw_lm()] and [run_vw_fastlmm()]. The [lme4::lmer()]-based
#' pipelines fit one model per vertex, so the same null would mean hundreds of
#' thousands of optimizer runs per permutation.
#'
#' For repeated measures, observations are also not freely exchangeable.
#' [run_vw_fastlmm()] handles that with restricted permutation, shuffling within
#' and between the exchangeability blocks its grouping factor induces (see
#' [make_perm_blocks()]).
#'
#' \strong{Why the cluster-wise methods are restricted in two pipelines.}
#' [run_voxw_lmm()] works on volumes, while the machinery here is surface-based
#' (`mris_fwhm` and `mri_surfcluster`), so they are unavailable there.
#' [run_vw_fed_aggr()] only ever sees per-site sufficient statistics, never
#' individual-level data, so it cannot *estimate* a smoothness: no site fits a
#' model locally, so the residuals `mris_fwhm` measures are never computed
#' anywhere. It accepts one through its `fwhm` argument instead, and then
#' corrects clusters normally. Nothing can be permuted there either way, which
#' is why `"tfce"` stays out (see `MTC_TFCE_SUPPORT`).
#'
#' \strong{Why `"mcz"` is not always available in practice.} It needs the Monte
#' Carlo simulation tables that FreeSurfer only ships for `fsaverage`. At a
#' lower-resolution `fs_template` there is nothing to look up, so `verywise`
#' falls back to `"rft"`, which derives the same cluster-level inference
#' analytically and needs no tables. The substitution is reported at runtime,
#' and the outputs name the method that actually ran (`rft_clust`, `*.grf.*`,
#' and `multiple_testing_correction` in the model summary).
#'
#' See `vignette("09-multiple-testing-correction")` for how to choose between
#' them.
#'
#' @returns A de-duplicated character vector of valid strategies.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
check_mtc <- function(mtc, call_fn = "run_vw_lmm") {
  if (!is.character(mtc) || !length(mtc)) {
    vw_error(c(
      "x" = "{.arg mtc} must be a character vector.",
      "i" = "Choose one or more of: {.or {.val {MTC_METHODS}}}."
    ))
  }

  unknown <- setdiff(mtc, MTC_METHODS)

  if (length(unknown)) {
    vw_error(c(
      "x" = "Unknown multiple testing correction: {.or {.val {unknown}}}.",
      "i" = "Choose one or more of: {.or {.val {MTC_METHODS}}}."
    ))
  }

  # Keep the canonical order rather than the order the user typed them in, so
  # that downstream output (and the yaml summary) is stable
  mtc <- MTC_METHODS[MTC_METHODS %in% mtc]

  # Single brackets: `[[` on a named *atomic* vector throws for a name it does
  # not hold, which would mask the message below with "subscript out of bounds"
  tfce_support <- unname(MTC_TFCE_SUPPORT[call_fn])

  if (is.na(tfce_support)) {
    vw_error(c(
      "x" = "{.fn {call_fn}} is not registered in {.var MTC_TFCE_SUPPORT}.",
      "i" = "Whether a pipeline accepts {.val tfce} is recorded there, so that
             the decision is not spelled out at each call site.",
      ">" = "Add an entry for it, see {.file R/mtc_correct.R}."
    ))
  }

  if ("tfce" %in% mtc && tfce_support != "yes") {
    # The two refusals need different messages. Saying "not affordable" to
    # someone using a closed-form pipeline that simply has no data to permute
    # is actively misleading: they would reasonably go looking for a faster
    # model, which cannot help.
    why <- switch(
      tfce_support,
      "cost" = c(
        "i" = "Threshold-free cluster enhancement needs a permutation null,
               which is only affordable for models solved in closed form.
               {.fn {call_fn}} fits one model per vertex, so the same null
               would mean hundreds of thousands of optimizer runs per
               permutation.",
        ">" = "Use {.fn run_vw_lm} for single-level models or
               {.fn run_vw_fastlmm} for a single random intercept, or choose
               {.or {.val {setdiff(MTC_METHODS, 'tfce')}}} here."
      ),
      "nodata" = c(
        "i" = "Threshold-free cluster enhancement needs a permutation null,
               i.e. the model refitted under many relabellings of the
               individual-level data. {.fn {call_fn}} never sees that data,
               only summary statistics, so there is nothing to permute at any
               price.",
        ">" = "Choose {.or {.val {setdiff(MTC_METHODS, 'tfce')}}} here, or run
               each site's own data through {.fn run_vw_fastlmm}, which
               permutes within exchangeability blocks."
      )
    )

    vw_error(c("x" = "{.val tfce} is not available in {.fn {call_fn}}.", why))
  }

  mtc
}


#' @title Validate the TFCE settings before a long run starts
#'
#' @description
#' Checks that a `tfce_control` object is usable *before* the models are fitted:
#' that the terms were named, and that the two suggested packages and the mesh
#' adjacency a permutation run needs are actually available.
#'
#' Failing here costs seconds. Failing after the model fitting step would throw
#' away however long that took.
#'
#' @param tfce_control A `tfce_control` object, see [tfce_control()], or
#'   `NULL`.
#' @param fs_template,hemi,FS_HOME Passed to [get_mesh_edges()] to confirm the
#'   mesh can be read (and to warm its cache).
#' @param verbose Logical.
#'
#' @returns The validated `tfce_control` object.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
check_tfce_control <- function(
  tfce_control,
  fs_template,
  hemi,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  verbose = TRUE
) {
  if (is.null(tfce_control)) {
    vw_error(c(
      "x" = "{.code mtc} includes {.val tfce}, but no {.arg tfce_control} was given.",
      ">" = "TFCE needs a permutation run per term, so the term(s) to correct
             must be named: {.code tfce_control = tfce_control(terms = \"age\")}."
    ))
  }

  if (!inherits(tfce_control, "tfce_control")) {
    vw_error(c(
      "x" = "{.arg tfce_control} must be built with {.fn tfce_control}.",
      "i" = "Got {.cls {class(tfce_control)}}."
    ))
  }

  if (is.null(tfce_control$terms)) {
    vw_error(c(
      "x" = "{.arg tfce_control} does not name any term to correct.",
      ">" = "Set {.code tfce_control(terms = ...)} using the names in the
             {.file stack_names.txt} output file."
    ))
  }

  # Both are suggested dependencies, so check up front rather than mid-run
  require_packages('igraph', call_fn = 'run_vw_lm')

  # Confirm the mesh is readable (and cache it, so the workers do not each
  # parse the surface file)
  get_mesh_edges(
    fs_template = fs_template,
    hemi = hemi,
    FS_HOME = FS_HOME,
    verbose = verbose
  )

  tfce_control
}


check_lambda_grid <- function(lambda_grid) {
  # The default grid is written once, in the signature of `lambda_search_control()`,
  # where `?lambda_search_control` and `args()` show it. Read it from there rather
  # than keeping a second copy here that could drift.
  if (is.null(lambda_grid)) {
    lambda_grid <- eval(formals(lambda_search_control)$grid)
  } else {
    lambda_grid <- as.numeric(lambda_grid)
    if (
      !length(lambda_grid) ||
        any(!is.finite(lambda_grid)) ||
        any(lambda_grid < 0)
    ) {
      vw_error(c(
        "x" = "{.arg grid} must be finite and non-negative.",
        "i" = "See {.fn lambda_search_control}."
      ))
    }
    lambda_grid <- sort(unique(lambda_grid))
  }

  lambda_grid
}


#' @title Validate the variance-ratio search settings
#'
#' @description
#' Accepts either a [lambda_search_control()] object or a plain named `list` holding
#' any subset of its arguments, so both of these work:
#'
#' ```r
#' lambda_search = lambda_search_control(n_refine_rounds = 0)
#' lambda_search = list(n_refine_rounds = 0)
#' ```
#'
#' A partial list is completed with the defaults. `NULL` gives the defaults.
#'
#' @param lambda_search A `lambda_search_control` object, a named `list`, or `NULL`.
#'
#' @returns A validated `lambda_search_control` object.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
check_lambda_search <- function(lambda_search) {
  if (is.null(lambda_search)) {
    return(lambda_search_control())
  }

  if (inherits(lambda_search, "lambda_search_control")) {
    return(lambda_search)
  }

  if (!is.list(lambda_search)) {
    vw_error(c(
      "x" = "{.arg lambda_search} must be built with {.fn lambda_search_control},
             or be a named list of its arguments.",
      "i" = "Got {.cls {class(lambda_search)}}.",
      ">" = "A bare grid now goes in the {.field grid} element:
             {.code lambda_search = list(grid = ...)}."
    ))
  }

  known <- names(formals(lambda_search_control))
  given <- names(lambda_search)

  if (is.null(given) || any(!nzchar(given))) {
    vw_error(c(
      "x" = "Every element of {.arg lambda_search} must be named.",
      "i" = "Expected {.or {.field {known}}}."
    ))
  }

  # Reject rather than ignore: a typo here would silently leave the default in
  # place, and the run would look like it honoured the request
  unknown <- setdiff(given, known)

  if (length(unknown)) {
    vw_error(c(
      "x" = "Unknown {.arg lambda_search} element{?s}:
                      {.field {unknown}}.",
      "i" = "Expected {.or {.field {known}}}.",
      ">" = "See {.fn lambda_search_control}."
    ))
  }

  do.call(lambda_search_control, lambda_search)
}


#' Validate and load hemisphere data
#'
#' @description
#' Checks if the input is a valid file path or numeric vector. If a `.mgh` file
#' path is provided, it automatically loads it. Validates that the number of
#' vertices matches the specified FreeSurfer template.
#'
#' @param hemi A numeric vector, a character string representing a file path
#'   (e.g., `.mgh`, `.gii`), or `NULL`.
#' @param fs_template A character string specifying the FreeSurfer template
#'   (e.g., `"fsaverage5"`, `"fsaverage"`).
#'
#' @return A numeric vector representing the surface data, or `NULL` if the input is `NULL`.
#'
check_hemi <- function(hemi, fs_template) {
  if (is.null(hemi)) {
    return(hemi)
  } # empty or file path: skip check

  hemi_name <- deparse(substitute(hemi))

  if (is.character(hemi)) {
    if (!file.exists(hemi)) {
      vw_error("{hemi_name} file not found: {.file {hemi}}")
    }

    if (grepl('\\.mgh$', hemi, ignore.case = TRUE)) {
      hemi <- load_mgh(hemi)
    } else {
      # nilearn.surface.load_surf_data()
      nilearn_surf_ext <- c(
        "\\.mgz$",
        "\\.gii$",
        "\\.nii$",
        "\\.nii\\.gz$",
        "\\.npy$",
        "\\.txt$",
        "\\.csv$"
      )

      if (
        !any(grepl(
          paste(nilearn_surf_ext, collapse = "|"),
          hemi,
          ignore.case = TRUE
        ))
      ) {
        vw_message(c(
          "!" = "{hemi_name}: unrecognised file extension in {.file {basename(hemi)}}.",
          " " = "nilearn will attempt to load it anyway but things may get weird.",
          ">" = "try reading it in yourself and providing a vector instead, or using 
                      one of the supported extensions (e.g. .mgh, .mgz, .csv... see `nilearn.surface.load_surf_data()`)"
        ))
      }

      return(hemi)
    }
  }

  hemi <- as.numeric(hemi)

  n_vert <- count_vertices(fs_template)

  if (length(hemi) < n_vert) {
    vw_error(
      "{hemi_name} vector length ({.warn {length(hemi)}}) does not match 
      {fs_template} template ({n_vert}), set `fs_template` to the correct resolution."
    )
  }

  if (length(hemi) > n_vert) {
    vw_message(
      "!" = "{hemi_name} vector length ({.warn {length(hemi)}}) does not match 
      {fs_template} template ({n_vert}), I will try to subset it."
    )
  }

  hemi
}


#' Validate a logical surface mask
#'
#' @description
#' Ensures the provided mask is a logical vector and matches the vertex
#' resolution of the specified FreeSurfer template.
#'
#' @param mask A logical vector used for thresholding, or `NULL`.
#' @param fs_template A character string specifying the FreeSurfer template.
#'
#' @return A logical vector, or `NULL` if the input is `NULL`.
#'
check_mask <- function(mask, fs_template) {
  if (is.null(mask)) {
    return(mask)
  } # empty or file path: skip check

  mask_name <- deparse(substitute(mask))

  if (!is.logical(mask)) {
    vw_error("{.arg {mask_name}} must be a logical vector or NULL.")
  }

  n_vert <- count_vertices(fs_template)

  if (length(mask) != n_vert) {
    vw_message(
      "!" = "{mask_name} vector length ({.warn {length(mask)}}) does not match 
      {fs_template} template ({n_vert}), I will try to subset it."
    )
  }

  mask
}
