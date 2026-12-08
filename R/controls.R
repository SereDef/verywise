#' @title Settings for the variance-ratio search
#'
#' @description
#' Groups the three knobs that control how the variance ratio
#' \eqn{\lambda = \tau^2/\sigma^2} is estimated at each vertex. Pass the result
#' to the `lambda_search` argument of [run_vw_fastlmm()] or
#' [run_vw_fed_aggr()].
#'
#' The defaults are sensible for essentially any dataset, so this exists for
#' the rare case where they are not: an unusual variance structure, or a run
#' where you want the old grid-only behaviour back.
#'
#' @param grid Numeric vector of candidate \eqn{\lambda} values for the coarse
#'   pass. Must be finite and non-negative; it is sorted and de-duplicated.
#'   The default is exactly zero plus 40 log-spaced values from \eqn{10^{-6}}
#'   to \eqn{10^{2}}, i.e. an ICC from 0 to 0.99. (`NULL` also selects it.)
#' @param n_refine Integer. How many new \eqn{\lambda} values to evaluate
#'   *inside* the winning bracket, per round. `0` disables refinement
#'   entirely, leaving the estimate on `grid`. Default: 8.
#' @param n_refine_rounds Integer. How many times to re-bracket and refine
#'   again. `0` also disables refinement. Default: 2.
#'
#' @details
#' The search runs in two stages. First every \eqn{\lambda} in `grid` is
#' evaluated at every vertex, which locates the right basin. Each vertex's
#' winner then sits in a bracket between its two grid neighbours, and the
#' refinement narrows that bracket.
#'
#' \strong{The two refinement arguments are different axes, not two ways of
#' saying the same thing:}
#'
#' * `n_refine` is the *width* of a round. Putting `n_refine` interior points
#'   in a bracket splits it into `n_refine + 1` pieces, so one round shrinks
#'   the bracket by that factor.
#' * `n_refine_rounds` is the *depth*: how many times that narrowing repeats.
#'
#' Precision is therefore multiplicative in the rounds —
#' \eqn{(\texttt{n\_refine}+1)^{\texttt{n\_refine\_rounds}}} — while the cost
#' grows only additively. That is the whole reason both are exposed: buying
#' resolution in several narrow rounds is much cheaper than buying it all in
#' one wide one. Measured on a 40-group, 200-vertex problem, counting the
#' \eqn{A(\lambda)} factorizations that dominate the work:
#'
#' | `n_refine` | `n_refine_rounds` | bracket shrinkage | factorizations |
#' |---|---|---|---|
#' | 8 | 1 | 9x | 85 |
#' | 8 | 2 | 81x | 294 |
#' | 80 | 1 | 81x | 361 |
#' | 2 | 6 | 729x | 487 |
#' | 728 | 1 | 729x | 2399 |
#'
#' \strong{When to change the defaults.}
#'
#' * `n_refine_rounds = 0` (or `n_refine = 0`) selects \eqn{\lambda} from
#'   `grid` alone. Faster, and the behaviour of `run_vw_fed_aggr()` before
#'   version 1.3.10, but it leaves a discretisation error of several percent on
#'   the variance components. Use it to reproduce an older run, or when you
#'   genuinely only need \eqn{\hat\beta} (the fixed effects are far less
#'   sensitive to \eqn{\lambda} than \eqn{\hat\tau^2} is).
#' * There is little point raising them. \eqn{\hat\lambda} has a sampling
#'   standard error of order \eqn{\sqrt{2/K}} with \eqn{K} groups — tens of
#'   percent for a typical study — and the default 81-fold narrowing is already
#'   orders of magnitude inside that. Refining further resolves noise.
#' * `grid` is worth widening if `run_vw_*` reports \eqn{\hat\lambda} piling up
#'   at its first or last value, which means the optimum lies outside the grid
#'   and no amount of refinement will find it. The default spans
#'   \eqn{\lambda \in [10^{-6}, 10^2]}, i.e. an ICC from essentially 0 to 0.99.
#'
#' @returns An object of class `lambda_search_control`: a `list` with `grid`,
#'   `n_refine` and `n_refine_rounds`.
#'
#' @seealso [run_vw_fastlmm()], [run_vw_fed_aggr()].
#'
#' @examples
#' lambda_search_control()
#'
#' # Grid only, no refinement
#' lambda_search_control(n_refine_rounds = 0)
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
lambda_search_control <- function(grid = c(0, 10^seq(-6, 2, length.out = 40)),
                             n_refine = 8L,
                             n_refine_rounds = 2L) {

  check_numeric_param(n_refine, integer = TRUE, lower = 0, upper = 1000)
  check_numeric_param(n_refine_rounds, integer = TRUE, lower = 0, upper = 20)

  structure(
    list(grid = check_lambda_grid(grid),
         n_refine = as.integer(n_refine),
         n_refine_rounds = as.integer(n_refine_rounds)),
    class = "lambda_search_control")
}


#' @title Print the variance-ratio search settings
#'
#' @param x A `lambda_search_control` object.
#' @param ... Ignored.
#'
#' @returns `x`, invisibly.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
#' @export
#'
print.lambda_search_control <- function(x, ...) {

  refining <- x$n_refine > 0L && x$n_refine_rounds > 0L

  cli::cli_text("{.cls lambda_search_control}")
  cli::cli_bullets(c(
    "*" = paste0("grid:            ", length(x$grid), " values in [",
                 signif(min(x$grid), 3), ", ", signif(max(x$grid), 3), "]"),
    "*" = paste0("n_refine:        ", x$n_refine),
    "*" = paste0("n_refine_rounds: ", x$n_refine_rounds),
    "i" = if (refining) {
      paste0("Narrows the grid bracket by about ",
             signif((x$n_refine + 1)^x$n_refine_rounds, 3), "x.")
    } else {
      "No refinement: lambda is taken from the grid."
    }))

  invisible(x)
}


#' @title Settings for threshold-free cluster enhancement
#'
#' @description
#' Collects the TFCE settings into a single validated object, so that the
#' `run_*` functions take one `tfce_control` argument rather than a handful of
#' loose ones. This mirrors how `lmm_control` wraps [lme4::lmerControl()].
#'
#' @param terms Character vector naming the model term(s) to correct, as they
#'   appear in the `stack_names.txt` output file. **Required** when
#'   `mtc` includes `"tfce"`: unlike the other corrections, TFCE costs a full
#'   permutation run *per term*, so the choice is explicit rather than implied.
#' @param nperm Number of permutations per term. Default: 1000. The smallest
#'   p-value obtainable is `1 / (nperm + 1)`, so `nperm` should be comfortably
#'   larger than `1 / p`.
#' @param tail `2` for a two-sided test (default), `1` or `-1` for one-sided.
#' @param E,H Cluster-extent and height exponents, see [vw_tfce()].
#'   Defaults: `E = 1`, `H = 2` (the convention for surface data).
#' @param n_steps Number of threshold steps to integrate over. Default: 100.
#' @param p Family-wise error threshold used to build the output cluster map.
#'   Default: 0.05.
#' @param perm_type Permutation scheme, used only by the mixed-model pipeline
#'   [run_vw_fastlmm()], where observations are not freely exchangeable. One of
#'   `"within_between"` (default), `"within"`, `"between"` or `"free"`, see
#'   [make_perm_blocks()]. Ignored by [run_vw_lm()], which permutes freely because
#'   it has no grouping factor.
#'
#' @returns An object of class `tfce_control`: a validated `list` with one
#'   element per argument.
#'
#' @seealso [run_vw_lm()], [vw_tfce()], [vw_tfce_threshold()].
#'
#' @examples
#' # Correct a single term with the defaults
#' tfce_control(terms = "age")
#'
#' # A cheaper configuration, e.g. while tuning a model
#' tfce_control(terms = c("age", "sexMale"), nperm = 200, n_steps = 50)
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
tfce_control <- function(terms = NULL,
                            nperm = 1000,
                            tail = 2,
                            E = 1,
                            H = 2,
                            n_steps = 100,
                            p = 0.05,
                            perm_type = c("within_between", "within",
                                          "between", "free")) {

  perm_type <- match.arg(perm_type)

  if (!is.null(terms)) {
    if (!is.character(terms) || !length(terms) || anyNA(terms)) {
      vw_error(c("x" = "{.arg terms} must be a character vector of model term names.",
                 "i" = "These are listed in the {.file stack_names.txt} output file."))
    }
    terms <- unique(terms)
  }

  check_numeric_param(nperm, integer = TRUE, lower = 1, upper = 1e6)
  check_numeric_param(tail, set = c(-1, 1, 2))
  check_numeric_param(E, lower = 0, upper = 10)
  check_numeric_param(H, lower = 0, upper = 10)
  check_numeric_param(n_steps, integer = TRUE, lower = 2, upper = 1000)
  check_numeric_param(p, lower = 0, upper = 1)

  if (p < 1 / (nperm + 1)) {
    vw_message(c(
      "!" = "{.arg nperm} = {.val {nperm}} cannot resolve a threshold of
             {.arg p} = {.val {p}}.",
      "i" = "The smallest p-value {.val {nperm}} permutations can produce is
             {.val {signif(1 / (nperm + 1), 3)}}.",
      ">" = "Increase {.arg nperm} to at least {.val {ceiling(1 / p) - 1}}."))
  }

  structure(
    list(terms = terms,
         nperm = as.integer(nperm),
         tail = as.integer(tail),
         E = E,
         H = H,
         n_steps = as.integer(n_steps),
         p = p,
         perm_type = perm_type),
    class = "tfce_control")
}


#' @export
print.tfce_control <- function(x, ...) {
  cli::cli_text("{.cls tfce_control}")
  cli::cli_bullets(c(
    "*" = paste0("terms:   ", if (is.null(x$terms)) "<none>" else paste(x$terms, collapse = ", ")),
    "*" = paste0("nperm:   ", x$nperm),
    "*" = paste0("tail:    ", x$tail),
    "*" = paste0("E, H:    ", x$E, ", ", x$H),
    "*" = paste0("n_steps: ", x$n_steps),
    "*" = paste0("p:       ", x$p),
    "*" = paste0("perm:    ", x$perm_type)))
  invisible(x)
}
