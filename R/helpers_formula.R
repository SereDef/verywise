# =============================================================================
# Formula parsing: split a model formula into outcome, fixed and random terms,
# and tell whether the brain measure is the outcome or a predictor.
#
# Internal:
#   unpack_formula()
#   drop_random_terms()
#   unpack_fastlmm_formula()
#   get_brain_role()
# =============================================================================

#' @title Unpack R formula
#'
#' @description
#' Get the terms for the (fixed) effect for the given formula.
#' Wors for `lme4` as well as regular `lm` style formulas.
#'
#' @param formula A formula object, for example specifying a LME model.
#' @param df A data.frame, for example the first element in the list
#'   output of \code{\link{imp2list}}.
#' @param return_X Logical. Whether to return the whole design matrix or
#'   just the (fixed) term names.
#'
#' @return A design matrix or a character vector of (fixed) term names.
#'
#' @author Serena Defina, 2026.
#'
unpack_formula <- function(formula, df, return_X = FALSE) {

  # 1. Drop random terms (if present)
  # width.cutoff to ensure long formulas are returned as a single 
  # character string rather than split after 60 char.
  if (any(grepl("\\|", deparse(formula, width.cutoff = 500L)))) {
    formula <- drop_random_terms(formula)
  }

  # 2. Drop response (lhs)
  rhs <- stats::delete.response(stats::terms(formula))

  # A brain measure on the right-hand side (brain as exposure, see
  # `run_vw_lm()`) is not in the phenotype data: a numeric placeholder is
  # enough to get the design matrix column names
  brain_rhs <- setdiff(grep("^vw_", all.vars(rhs), value = TRUE), names(df))
  for (v in brain_rhs) df[[v]] <- rep(1, nrow(df))

  # 3. Build design matrix
  X <- stats::model.matrix(rhs, data = df)

  if (return_X) return(X) else {
    # Extract term names
    fixed_terms <- colnames(X)
    return(fixed_terms)
  }
}


#' @title Remove random terms from formula
#' 
#' @keywords internal 
drop_random_terms <- function(formula) {
  # Remove (... | ...) bar terms 
  rhs_str <- deparse(formula[[length(formula)]], width.cutoff = 500L)
  
  # Remove each (expr | group) block, including surrounding +
  rhs_str <- gsub("\\s*\\+\\s*\\([^)]*\\|[^)]*\\)", "", rhs_str)
  rhs_str <- gsub("\\([^)]*\\|[^)]*\\)\\s*\\+\\s*", "", rhs_str)
  rhs_str <- gsub("^\\([^)]*\\|[^)]*\\)$", "1", rhs_str)
  rhs_str <- trimws(rhs_str)
  if (nchar(rhs_str) == 0L) rhs_str <- "1"

  response <- if (length(formula) == 3L) deparse(formula[[2L]]) else NULL
  f <- stats::reformulate(rhs_str, response = response)
  environment(f) <- environment(formula)
  f
}


#' @title Split a mixed-model formula into its fixed part and grouping factor
#'
#' @description
#' Validates that `formula` specifies **exactly one random intercept** and
#' nothing more, then returns the fixed-effect formula and the name of the
#' grouping variable.
#'
#' @param formula A model formula, e.g. `vw_thickness ~ age + sex + (1 | id)`.
#'
#' @details
#' The closed form used by [run_vw_fastlmm()] is only valid for a single random intercept with
#' homoscedastic residuals, because that is what makes the marginal covariance
#' block-diagonal with the compound-symmetric blocks exploited above. Random
#' slopes, nested and crossed terms all break that structure.
#'
#' `run_vw_lmm()` accepts arbitrary `lme4` formulas, so this cannot be left
#' implicit: anything richer is rejected here with a pointer to that function,
#' rather than silently fitted as something it is not.
#'
#' @returns A `list` with the fixed-effect `formula` and the `group` variable
#'   name.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
unpack_fastlmm_formula <- function(formula) {

  bars <- reformulas::findbars(formula)

  if (!length(bars)) {
    vw_error(c(
      "x" = "{.arg formula} has no random effect.",
      ">" = "Add a random intercept, e.g. {.code + (1 | id)}, or use
             {.fn run_vw_lm} for a single-level model."))
  }

  if (length(bars) > 1L) {
    vw_error(c(
      "x" = "{.arg formula} has {.val {length(bars)}} random-effect terms.",
      "i" = "{.fn run_vw_fastlmm} solves a single random intercept in closed
             form, which needs exactly one grouping factor.",
      ">" = "Use {.fn run_vw_lmm} for crossed or nested random effects."))
  }

  bar <- bars[[1]]

  # bar is the expression `lhs | rhs`
  lhs <- bar[[2]]
  rhs <- bar[[3]]

  if (!identical(lhs, quote(1)) && !identical(lhs, 1)) {
    vw_error(c(
      "x" = "{.arg formula} has a random {.emph slope}:
             {.code ({deparse(lhs)} | {deparse(rhs)})}.",
      "i" = "{.fn run_vw_fastlmm} only supports a random intercept,
             {.code (1 | group)}.",
      ">" = "Use {.fn run_vw_lmm} for random slopes."))
  }

  if (!is.name(rhs)) {
    vw_error(c(
      "x" = "{.arg formula} groups by {.code {deparse(rhs)}}, which is not a
             single variable.",
      "i" = "{.fn run_vw_fastlmm} needs one grouping factor; nested
             ({.code a/b}) and interaction ({.code a:b}) groupings are not
             supported.",
      ">" = "Use {.fn run_vw_lmm}, or precompute the grouping as one column."))
  }

  list(formula = reformulas::nobars(formula),
       group = as.character(rhs))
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
get_brain_role <- function(formula) {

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
