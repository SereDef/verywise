check_formula <- function(formula, measure_control = TRUE,
                          allow_exposure = FALSE) {
  if (missing(formula) || !inherits(formula, "formula")) {
    stop("`formula` must be a valid R formula object.")
  }

  # Voxel-wise pipeline: the outcome is always the first variable and it is not
  # a `vw_` surface metric
  if (!measure_control) return(gsub("vw_", "", all.vars(formula)[1]))

  brain <- vw_brain_role(formula)

  if (brain$role == "exposure" && !allow_exposure) {
    vw_error(c(
      "x" = "The brain measure {.val {brain$var}} is on the right-hand side of
             `formula`.",
      "i" = "Brain measures as exposure are only supported by {.fn run_vw_lm}.",
      ">" = "Here, the brain measure must be the outcome, e.g.
             {.code vw_thickness ~ age + sex}."))
  }

  measure <- gsub("^vw_", "", brain$var)

  check_measure(measure)

  return(measure)
}


#' @title Locate the brain measure in a model formula
#'
#' @description
#' The brain (surface) measure is the variable whose name starts with `vw_`. It
#' can be either the **outcome** (left-hand side, e.g.
#' `vw_thickness ~ age + sex`) or, in [run_vw_lm()] only, the **exposure**
#' (right-hand side, e.g. `bmi ~ vw_thickness + age + sex`). In the latter case
#' it may also enter interactions (`bmi ~ vw_thickness * sex`).
#'
#' @param formula A model formula.
#'
#' @returns A `list` with elements `role` (`"outcome"` or `"exposure"`), `var`
#'   (the name of the brain variable) and `outcome` (the name of the outcome
#'   variable, identical to `var` when the brain is the outcome).
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
vw_brain_role <- function(formula) {

  has_lhs <- length(formula) == 3L

  lhs <- if (has_lhs) all.vars(formula[[2L]]) else character(0)
  rhs <- all.vars(formula[[length(formula)]])

  brain_lhs <- grep("^vw_", lhs, value = TRUE)
  brain_rhs <- unique(grep("^vw_", rhs, value = TRUE))

  if (length(brain_rhs) == 0L) {
    # Brain as outcome (the default). NOTE: when no `vw_` variable is found at
    # all, the first variable is returned, so that `check_measure()` can tell
    # the user it is not a valid brain metric.
    var <- all.vars(formula)[1]
    return(list(role = "outcome", var = var, outcome = var))
  }

  if (length(brain_lhs) > 0L) {
    vw_error(c("x" = "Brain measures found on both sides of `formula`:
                      {.val {c(brain_lhs, brain_rhs)}}.",
               "i" = "Only one brain measure per model is supported, either as
                      the outcome or as the exposure."))
  }

  if (length(brain_rhs) > 1L) {
    vw_error(c("x" = "More than one brain measure on the right-hand side of
                      `formula`: {.val {brain_rhs}}.",
               "i" = "Only one brain measure per model is supported."))
  }

  if (length(lhs) != 1L) {
    vw_error(c("x" = "When the brain measure is the exposure, `formula` needs a
                      single (phenotype) outcome variable on its left-hand side.",
               "i" = "For example: {.code bmi ~ {brain_rhs} + age + sex}."))
  }

  list(role = "exposure", var = brain_rhs, outcome = lhs)
}

check_measure <- function(measure, 
                          fs_metrics = c("thickness", "area", "area.pial", "curv", "jacobian_white", "pial", "pial_lgi", "sulc", "volume",
                                         "w_g.pct", "white.H", "white.K")) {
  
  if (!measure %in% fs_metrics) {
    stop(sprintf("The outcome in `formula` should be a brain surface metric. '%s' is not a valid metric. See `?run_vw_lmm`", measure))
  }

  return(invisible(NULL))
  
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

check_data_list <- function(data_list, folder_id, formula) {

  if (!is.list(data_list) || length(data_list) == 0) {
    stop("`data_list` must be a non-empty list of data.frames.")
  }

  data1 <- data_list[[1]]

  check_data_frame(data1, folder_id, formula)

  # TODO: check that is in "long" format ...?

  # Ensure all data.frames are equivalent to data1
  if (!all(vapply(data_list,
                  function(df) { identical(df[,folder_id], data1[,folder_id]) &&
                      identical(names(df), names(data1)) }, logical(1)))) {
    stop("Each data.frame in `data_list` must have identical dimensions.")
  }

  invisible(NULL)
}

check_data_frame <- function(data, folder_id, formula) {

  stopifnot(inherits(data, "data.frame"))

  if (!(folder_id %in% names(data))) {
    stop(sprintf("Folder ID '%s' not found in data.", folder_id))
  }

  if (any(is.na(data[folder_id]))) {
    stop(sprintf("Folder ID '%s' contains missing values. This is not allowed, please remove any NAs.",
                 folder_id))
  }

  if (any(duplicated(data[folder_id]))) {
    stop(sprintf("Folder IDs must be unique.'%s' contains duplicates.", folder_id))
  }

  # Everything except the brain measure (outcome or exposure), which is not in
  # the phenotype data
  terms <- setdiff(all.vars(formula), vw_brain_role(formula)$var)
  missing_vars <- !(terms %in% names(data))

  if (any(missing_vars)) {
    stop(sprintf("Variables: '%s' are specified in the formula but not present in the data.",
                 terms[missing_vars]))
  }

  invisible(NULL)
}


check_stack_file <- function(fixed_terms, outp_dir) {

  stack_ids <- data.frame("stack_number" = seq_along(fixed_terms),
                          "stack_name" = as.character(fixed_terms),
                          stringsAsFactors = FALSE)

  stack_file <- file.path(outp_dir, "stack_names.txt")

  if (file.exists(stack_file)) {
    # Read existing file
    existing_stack_ids <- utils::read.table(stack_file,
                                            header = TRUE,
                                            sep = "\t",
                                            stringsAsFactors = FALSE)
    # Compare with new stacks
    if (!identical(existing_stack_ids, stack_ids)) {
      stop(sprintf("A `stack_names.txt` file already exists in `%s`", outp_dir),
           " but its content looks different than expected from your formula. ",
           "This is not allowed to avoid overwriting results by mistake. ",
           "Please use different output directories for different models. ",
           "If overwriting was intentional, please manually delete the existing",
           " `stack_names.txt` file.")
    }
  } else {
    # Write it
    utils::write.table(stack_ids, stack_file, sep = "\t", row.names = FALSE)
  }
}


check_cov_spec <- function(save_cov, fixed_terms) {
  if (is.null(save_cov)) return(NULL)
  
  if (length(save_cov) != 2) {
    vw_error("Only one covariance can be extracted at the moment, specify 2 terms.")
  }
  missing_terms <- setdiff(save_cov, fixed_terms) 
  if (length(missing_terms) > 0) {
    vw_error(c("Term?s {.val {missing_terms}} not present in the model.",
               "i" = "Available terms: {.or fixed_terms}"))
  }
  which(fixed_terms %in% save_cov)
}

check_ss_exists <- function(path, hemi, measure, fs_template = "fsaverage") {

  # First try the exact requested template
  ss_file <- paste(hemi, measure, fs_template, "supersubject.rds", sep = ".")
  ss_path <- file.path(path, ss_file)

  if (file.exists(ss_path)) {
    # Exact match — validate rownames file too
    .check_rownames_present(path, ss_file)
    return(ss_file)
  }

  # Fallback: glob for any available template
  pattern <- paste0("^", hemi, "\\.", measure, "\\.fsaverage[^.]*\\.supersubject\\.rds$")
  hits <- list.files(path, pattern = pattern)

  if (length(hits) == 0L) return(NULL)  # no SS at all → build from scratch

  if (length(hits) > 1L) {
    # Pick highest resolution available
    tmpl_order <- paste0("fsaverage", c("", 6:3))
    ranks <- match(sub("^[^.]+\\.[^.]+\\.(fsaverage[^.]*)\\.supersubject\\.rds$",
                       "\\1", hits), tmpl_order)
    hits <- hits[order(ranks, na.last = TRUE)]
  }

  found_file <- hits[1L]
  found_tmpl <- sub("^[^.]+\\.[^.]+\\.(fsaverage[^.]*)\\.supersubject\\.rds$",
                    "\\1", found_file)

  .check_rownames_present(path, found_file)
  return(found_file)  # caller gets the real filename, including real template
}

# Internal helper — avoids repeating the rownames check
.check_rownames_present <- function(path, ss_file) {
  rn_file <- sub("\\.fsaverage[^.]*\\.supersubject\\.rds$", ".ss.rownames.csv", ss_file)
  rn_path <- file.path(path, rn_file)
  if (!file.exists(rn_path)) {
    vw_error(c("x" = "Super-subject file {.err {ss_file}} found in {.file {path}} but its `.ss.rownames.csv` is missing.",
               ">" = "Re-run build_supersubject() with save_rds = TRUE to regenerate it."))
  }
  invisible(TRUE)
}


check_weights <- function(weights, data1) {

  if (is.null(weights)) return(invisible(NULL))

  if (is.character(weights) && length(weights) == 1) {
    if (weights %in% names(data1)) return(invisible(NULL))
    stop(sprintf("Weights variable '%s' not found in data.", weights))
  }

  if (is.numeric(weights)) {
    if (length(weights) == nrow(data1)) return(invisible(NULL))
    stop("Weights vector has not the same dimensions as data.")
  }

  stop("The weights format you provided is not valid.")
}

check_cores <- function(n_cores){

  n_cores <- as.integer(n_cores)
  avail_cores <- parallelly::availableCores()
  avail_connections <- parallelly::freeConnections()

  if (n_cores < 1) vw_error("`n_cores` should be an integer that is 1 or higher.")

  if (n_cores > avail_cores) {
    vw_message(c("!" = "You requested {n_cores} cores but only {avail_cores} are available.", 
                 " " = "Resetting `n_cores` to {.val {avail_cores-1}}."), verbose = TRUE)
    n_cores <- as.integer(avail_cores-1)
  }

  if (n_cores > avail_connections) {
    vw_message(c("!" = "{n_cores} cores exceeds R limit of {avail_connections} free connections for user operations.", 
                 " " = "Reducing the number of parallel processes to {.val {avail_connections-1}}."), verbose = TRUE)
    n_cores <- as.integer(min(n_cores, parallelly::freeConnections() - 1))
  }

  return(n_cores)
}

check_freesurfer_setup <- function(FS_HOME, verbose=TRUE) {

  # Set up the necessary FreeSurfer global variables
  if (is.null(FS_HOME) | FS_HOME == "") {

    if (Sys.getenv("FREESURFER_HOME") == "") {
      stop("FREESURFER_HOME needs to be specified or set up.")
    }
    # This is the default already but I recall that in case the user set this
    # after the package was compiled
    FS_HOME <- Sys.getenv("FREESURFER_HOME")

  } else {
  
    exit_code <- system(
      paste("source", file.path(FS_HOME, "SetUpFreeSurfer.sh"), "2>/dev/null"),
      ignore.stdout = TRUE)
    
    if (exit_code != 0) { # --> sourcing failed
      stop(FS_HOME, " is not a FREESURFER_HOME directory.")
    }

    Sys.setenv(FREESURFER_HOME = FS_HOME)

  }

  vw_message("Using FreeSurfer version {.val3 { basename(FS_HOME) }}", 
             type = 'note', verbose = verbose)

  if (Sys.getenv("SUBJECTS_DIR") == "") {
    Sys.setenv(SUBJECTS_DIR = file.path(FS_HOME, "subjects"))
  }
  # Add $FREESURFER_HOME/bin to $PATH (if not there already) so that FreeSurfer
  # commands can also be called from RStudio
  if (!grepl(file.path(FS_HOME, "bin"), Sys.getenv("PATH"))) {
    Sys.setenv(PATH = paste(Sys.getenv("PATH"),
                            file.path(FS_HOME, "bin"), sep=":"))
  }
  return(invisible(NULL))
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
#' [vw_perm_blocks()]).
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
    vw_error(c("x" = "{.arg mtc} must be a character vector.",
               "i" = "Choose one or more of: {.or {.val {MTC_METHODS}}}."))
  }

  unknown <- setdiff(mtc, MTC_METHODS)

  if (length(unknown)) {
    vw_error(c("x" = "Unknown multiple testing correction: {.or {.val {unknown}}}.",
               "i" = "Choose one or more of: {.or {.val {MTC_METHODS}}}."))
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
      ">" = "Add an entry for it, see {.file R/pipeline_helpers.R}."))
  }

  if ("tfce" %in% mtc && tfce_support != "yes") {

    # The two refusals need different messages. Saying "not affordable" to
    # someone using a closed-form pipeline that simply has no data to permute
    # is actively misleading: they would reasonably go looking for a faster
    # model, which cannot help.
    why <- switch(tfce_support,
      "cost" = c(
        "i" = "Threshold-free cluster enhancement needs a permutation null,
               which is only affordable for models solved in closed form.
               {.fn {call_fn}} fits one model per vertex, so the same null
               would mean hundreds of thousands of optimizer runs per
               permutation.",
        ">" = "Use {.fn run_vw_lm} for single-level models or
               {.fn run_vw_fastlmm} for a single random intercept, or choose
               {.or {.val {setdiff(MTC_METHODS, 'tfce')}}} here."),
      "nodata" = c(
        "i" = "Threshold-free cluster enhancement needs a permutation null,
               i.e. the model refitted under many relabellings of the
               individual-level data. {.fn {call_fn}} never sees that data,
               only summary statistics, so there is nothing to permute at any
               price.",
        ">" = "Choose {.or {.val {setdiff(MTC_METHODS, 'tfce')}}} here, or run
               each site's own data through {.fn run_vw_fastlmm}, which
               permutes within exchangeability blocks."))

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
#' @param tfce_control A `vw_tfce_control` object, see [vw_tfce_control()], or
#'   `NULL`.
#' @param fs_template,hemi,FS_HOME Passed to [vw_mesh_edges()] to confirm the
#'   mesh can be read (and to warm its cache).
#' @param verbose Logical.
#'
#' @returns The validated `vw_tfce_control` object.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
check_tfce_control <- function(tfce_control, fs_template, hemi,
                               FS_HOME = Sys.getenv("FREESURFER_HOME"),
                               verbose = TRUE) {

  if (is.null(tfce_control)) {
    vw_error(c(
      "x" = "{.code mtc} includes {.val tfce}, but no {.arg tfce_control} was given.",
      ">" = "TFCE needs a permutation run per term, so the term(s) to correct
             must be named: {.code tfce_control = vw_tfce_control(terms = \"age\")}."))
  }

  if (!inherits(tfce_control, "vw_tfce_control")) {
    vw_error(c("x" = "{.arg tfce_control} must be built with {.fn vw_tfce_control}.",
               "i" = "Got {.cls {class(tfce_control)}}."))
  }

  if (is.null(tfce_control$terms)) {
    vw_error(c(
      "x" = "{.arg tfce_control} does not name any term to correct.",
      ">" = "Set {.code vw_tfce_control(terms = ...)} using the names in the
             {.file stack_names.txt} output file."))
  }

  # Both are suggested dependencies, so check up front rather than mid-run
  require_packages('igraph', call_fn = 'run_vw_lm')

  # Confirm the mesh is readable (and cache it, so the workers do not each
  # parse the surface file)
  vw_mesh_edges(fs_template = fs_template, hemi = hemi, FS_HOME = FS_HOME,
                verbose = verbose)

  tfce_control
}


check_numeric_param <- function(param, lower = -Inf, upper = Inf,
  integer = FALSE, set = NULL) {
  
  param_name <- deparse(substitute(param))

  if (!is.numeric(param) || length(param) != 1 || is.na(param)) {
    cli::cli_abort("{.strong {param_name}} must be a single numeric value.")
  }
  if (integer && (param %% 1 != 0)) {
    cli::cli_abort("{.strong {param_name}} must be an integer.")
  }
  if (param < lower || param > upper) {
    cli::cli_abort("{.strong {param_name}} must be between:
       {.val {lower}} and {.val {upper}}.")
  }
  if (!is.null(set) && !param %in% set) {
    cli::cli_abort("{.strong {param_name}} must be one of: {.or {.val {set}}}.")
  }
}

check_row_match <- function(ss_file, pheno, folder_ids) {

  rownames_file <- gsub('.fsaverage\\d*\\.supersubject.bk',
                        '.ss.rownames.csv', ss_file)

  ss_rownames <- scan(file = rownames_file,
                      what = character(), sep = "\n", quiet = TRUE)

  if (!identical(ss_rownames, folder_ids)) {

    vw_message(' * matching phenotype with brain surface data')

    # There should be no NA in match(ss_rownames, folder_ids) because
    # there should be no ss_rownames that are not in folder_id
    # (see build_supersubject and subset_supersubject functions)
    matching_key <- match(ss_rownames, folder_ids)
    if (any(is.na(matching_key))) stop("Some rows in ss are not in `folder_id`.")
    
    # Match the row names in ss
    if (inherits(pheno, "data.frame")) {
       pheno <- pheno[matching_key, ]
    } else {
      # folder_id should be identical in all dfs (see check_data_list)
      pheno <- lapply(pheno, function(df) { return(df[matching_key, ])})
    }

    # Note the user was already notified and an error should have already occurred
    # if the drop was above the cutoff
    obs_drop <- length(folder_ids) - length(matching_key)
    if (obs_drop > 0) {
      vw_message('   ', obs_drop, ' observations were dropped from phenotype.')
    }
  }

  return(pheno)
}

# validate_hemi_vw_lmm_inputs <- function(formula, data_list, subj_dir, outp_dir,
#                                         folder_id, hemi, fwhm, mcz_thr, cwp_thr, seed, n_cores) {
#   check_formula(formula)
#   check_data_list(data_list, folder_id)
#   check_directory(subj_dir, "subj_dir")
#   if (!is.null(outp_dir)) check_directory(dirname(outp_dir), "outp_dir parent")
#   check_hemi(hemi)
#   check_numeric_param(fwhm, "fwhm", lower = 0)
#   check_numeric_param(mcz_thr, "mcz_thr", lower = 0)
#   check_numeric_param(cwp_thr, "cwp_thr", lower = 0, upper = 1)
#   check_numeric_param(seed, "seed", integer = TRUE)
#   check_numeric_param(n_cores, "n_cores", lower = 1, integer = TRUE)
# }

check_lambda_grid <- function(lambda_grid) {

  # The default grid is written once, in the signature of `vw_lambda_search()`,
  # where `?vw_lambda_search` and `args()` show it. Read it from there rather
  # than keeping a second copy here that could drift.
  if (is.null(lambda_grid)) {
    lambda_grid <- eval(formals(vw_lambda_search)$grid)
  } else {
    lambda_grid <- as.numeric(lambda_grid)
    if (!length(lambda_grid) || any(!is.finite(lambda_grid)) ||
        any(lambda_grid < 0)) {
      vw_error(c("x" = "{.arg grid} must be finite and non-negative.",
                 "i" = "See {.fn vw_lambda_search}."))
    }
    lambda_grid <- sort(unique(lambda_grid))
  }

  lambda_grid
}


#' @title Validate the variance-ratio search settings
#'
#' @description
#' Accepts either a [vw_lambda_search()] object or a plain named `list` holding
#' any subset of its arguments, so both of these work:
#'
#' ```r
#' lambda_search = vw_lambda_search(n_refine_rounds = 0)
#' lambda_search = list(n_refine_rounds = 0)
#' ```
#'
#' A partial list is completed with the defaults. `NULL` gives the defaults.
#'
#' @param lambda_search A `vw_lambda_search` object, a named `list`, or `NULL`.
#'
#' @returns A validated `vw_lambda_search` object.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
check_lambda_search <- function(lambda_search) {

  if (is.null(lambda_search)) return(vw_lambda_search())

  if (inherits(lambda_search, "vw_lambda_search")) return(lambda_search)

  if (!is.list(lambda_search)) {
    vw_error(c(
      "x" = "{.arg lambda_search} must be built with {.fn vw_lambda_search},
             or be a named list of its arguments.",
      "i" = "Got {.cls {class(lambda_search)}}.",
      ">" = "A bare grid now goes in the {.field grid} element:
             {.code lambda_search = list(grid = ...)}."))
  }

  known <- names(formals(vw_lambda_search))
  given <- names(lambda_search)

  if (is.null(given) || any(!nzchar(given))) {
    vw_error(c("x" = "Every element of {.arg lambda_search} must be named.",
               "i" = "Expected {.or {.field {known}}}."))
  }

  # Reject rather than ignore: a typo here would silently leave the default in
  # place, and the run would look like it honoured the request
  unknown <- setdiff(given, known)

  if (length(unknown)) {
    vw_error(c("x" = "Unknown {.arg lambda_search} element{?s}:
                      {.field {unknown}}.",
               "i" = "Expected {.or {.field {known}}}.",
               ">" = "See {.fn vw_lambda_search}."))
  }

  do.call(vw_lambda_search, lambda_search)
}
