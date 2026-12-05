# =============================================================================
# Closed-form linear mixed model with a single random intercept.
#
# `run_vw_lmm()` calls `lme4::lmer()` once per vertex: an optimizer run per
# vertex, which is general but slow. For the common
# `vw_thickness ~ ... + (1 | id)` model the solution can instead be written in
# closed form and vectorized over vertices, which is what this file does and
# what `run_vw_fastlmm()` uses.
#
# The model is
#
#   y = X beta + Z u + e ,   u ~ N(0, tau^2 I_K) ,   e ~ N(0, sigma^2 I_n)
#
# so the marginal covariance V = sigma^2 (I + lambda Z Z') is block diagonal
# with blocks I_{n_k} + lambda J_{n_k}, where lambda = tau^2 / sigma^2. Its
# inverse has the same shape, which is the whole trick: with
# w_k = lambda / (1 + n_k lambda),
#
#   A(lambda) = X'V^-1 X sigma^2 = X'X     - sum_k w_k (X_k'1)(1'X_k)
#   B(lambda) = X'V^-1 Y sigma^2 = X'Y     - sum_k w_k (X_k'1)(1'Y_k)
#   C(lambda) = Y'V^-1 Y sigma^2 = Y'Y     - sum_k w_k (1'Y_k)^2
#
# Everything on the right is a *group sufficient statistic*, so one pass over a
# chunk of vertices gives the fit at any lambda. The remaining one-dimensional
# problem (profile out lambda) is solved on a grid, per vertex.
#
# The same algebra already powers the federated pipeline, where the groups are
# study sites (see `chunk_dlmm()` in `fed_helpers.R`). The difference here is
# that groups are participants, so there are thousands rather than a handful:
# the per-group loop is replaced by matrix products over a p x K matrix of
# group sums.
# =============================================================================


# Rows of the `mfit` output matrix (in this order). These are also the suffixes
# of the corresponding .mgh files.
FASTLMM_FIT_STATS <- c("lambda", "icc", "sigma2", "tau2", "aic")

# Pretty labels for the printed / yaml summary
FASTLMM_FIT_LABELS <- c(lambda = "Variance ratio \u03bb",
                        icc    = "ICC",
                        sigma2 = "Residual variance \u03c3\u00b2",
                        tau2   = "Random intercept variance \u03c4\u00b2",
                        aic    = "AIC")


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
#' The closed form in this file is only valid for a single random intercept with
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


#' @title Pre-compute the design and the lambda profile of a vertex-wise fast LMM
#'
#' @description
#' Everything that does not depend on the brain data: the design matrix, the
#' group sums, and, for each candidate variance ratio \eqn{\lambda}, the
#' Cholesky factor of \eqn{A(\lambda)} and the log-determinants needed by the
#' profile likelihood.
#'
#' @param formula A model formula with exactly one random intercept, see
#'   [unpack_fastlmm_formula()].
#' @param data_list A `list` of `data.frame`s, see [imp2list()].
#' @param REML Logical. Optimize the restricted likelihood (`TRUE`, default) or
#'   the likelihood.
#' @param lambda_search Settings for the variance-ratio search: a
#'   [vw_lambda_search()] object, a named `list` of its arguments, or `NULL`
#'   for the defaults.
#' @param ridge Numeric ridge penalty added to the diagonal of
#'   \eqn{A(\lambda)}, for numerical stability. Default: 0.
#' @param chol_tol Numeric. Smallest acceptable Cholesky pivot, see [vw_chol()].
#' @param verbose Logical.
#'
#' @details
#' `ridge` and `chol_tol` are deliberately *not* part of `lambda_search`: they
#' govern the Cholesky factorization of \eqn{A(\lambda)} at a *given*
#' \eqn{\lambda}, which also happens on paths where nothing is being searched
#' for (the final refit at the chosen \eqn{\lambda}, and the permutation refits
#' behind `mtc = "tfce"`). They are properties of the design matrix's
#' conditioning, not of the search strategy.
#'
#' @returns An object of class `vw_fastlmm_template`: a `list` with one entry
#'   per imputed dataset (`fits`) plus the shared `terms`, `group`, `keep`,
#'   `n_obs`, `n_groups`, `n_terms`, `df`, `REML` and `m`.
#'
#' @seealso [chunk_fastlmm()], which consumes this, and [run_vw_fastlmm()].
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
precompile_fastlmm <- function(formula,
                               data_list,
                               REML = TRUE,
                               lambda_search = NULL,
                               ridge = 0,
                               chol_tol = 1e-12,
                               verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Pre-compute design and variance profile',
                                      spinner = TRUE)

  parts <- unpack_fastlmm_formula(formula)
  group_var <- parts$group

  rhs_terms <- stats::delete.response(stats::terms(parts$formula))

  m <- length(data_list)

  lambda_search <- check_lambda_search(lambda_search)
  lambda_grid <- lambda_search$grid

  # 1. Model frames: drop observations missing any model variable --------------
  frames <- lapply(data_list, function(imp) {

    if (!group_var %in% names(imp)) {
      vw_error("Grouping variable {.val {group_var}} is not in the phenotype data.")
    }

    mf <- stats::model.frame(rhs_terms, data = imp, na.action = stats::na.pass)

    complete <- stats::complete.cases(mf) & !is.na(imp[[group_var]])

    list(mf = mf[complete, , drop = FALSE],
         keep = which(complete),
         group = imp[[group_var]][complete])
  })

  keep <- frames[[1]]$keep

  if (!all(vapply(frames, function(f) identical(f$keep, keep), logical(1)))) {
    vw_error("Missing pattern is inconsistent across imputations.")
  }

  n_obs <- length(keep)

  if (n_obs == 0L) vw_error("No complete observations left to fit the model.")

  # The grouping is structural, so it must not differ between imputations
  group_raw <- frames[[1]]$group

  if (!all(vapply(frames, function(f) identical(as.character(f$group),
                                                as.character(group_raw)),
                  logical(1)))) {
    vw_error(c("x" = "The grouping variable {.val {group_var}} differs across
                      imputed datasets.",
               "i" = "Random-effect groupings should not be imputed."))
  }

  # Recode to a contiguous 1..K integer index, which is what the group sums below
  # assume
  group_levels <- unique(as.character(group_raw))
  group <- match(as.character(group_raw), group_levels)
  n_groups <- length(group_levels)

  if (n_groups < 2L) {
    vw_error(c("x" = "{.val {group_var}} has only {.val {n_groups}} level.",
               ">" = "A random intercept needs at least 2 groups; use
                      {.fn run_vw_lm} if there is no clustering."))
  }

  if (n_groups == n_obs) {
    vw_message(c("!" = "{.val {group_var}} has exactly one observation per group
                        ({.val {n_groups}}).",
                 "i" = "The random intercept is then not separable from the
                        residual; consider {.fn run_vw_lm}."),
               verbose = verbose)
  }

  n_per_group <- tabulate(group, nbins = n_groups)

  # 2. Per-imputation design, group sums and lambda profile -------------------
  X_list <- lapply(frames, function(f) stats::model.matrix(rhs_terms, data = f$mf))

  term_names <- colnames(X_list[[1]])
  n_terms <- length(term_names)

  if (!all(vapply(X_list, function(x) identical(colnames(x), term_names), logical(1)))) {
    vw_error(c("x" = "The design matrix is not the same across imputations.",
               "i" = "This usually means a factor has different levels in
                      different imputed datasets."))
  }

  df <- if (REML) n_obs - n_terms else n_obs

  if (df <= 0L) {
    vw_error(c("x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."))
  }

  fits <- vector("list", m)

  for (i in seq_len(m)) {

    X <- X_list[[i]]

    rank_i <- qr(X)$rank
    if (rank_i < n_terms) {
      vw_error(c("x" = "The design matrix is rank deficient
                        (rank {.val {rank_i}} < {.val {n_terms}} terms).",
                 ">" = "Check for collinear or constant predictors:
                        {.or {.val {term_names}}}."))
    }

    # Group sums of the design rows: G[, k] = X_k' 1_{n_k}  (p x K)
    G <- t(.rowsum_by_group(X, group, n_groups))

    XtX <- crossprod(X)

    # Profile over lambda: everything here is vertex-independent
    lambda_prof <- Filter(Negate(is.null), lapply(lambda_grid, function(lambda) {
      .fastlmm_lambda_profile(lambda, XtX = XtX, G = G,
                              n_per_group = n_per_group,
                              ridge = ridge, chol_tol = chol_tol)
    }))

    if (!length(lambda_prof)) {
      vw_error(c(
        "x" = "The design matrix is not positive-definite at any
               {.arg lambda_search} grid value.",
        ">" = "Check for collinear predictors, or pass a small
               {.arg ridge} (e.g. {.val {1e-6}})."))
    }

    fits[[i]] <- list(X = X, G = G, XtX = XtX, lambda_prof = lambda_prof)
  }

  if (verbose) cli::cli_progress_done()

  structure(
    list(fits = fits,
         terms = term_names,
         group = group,
         group_levels = group_levels,
         n_per_group = n_per_group,
         keep = keep,
         n_obs = n_obs,
         n_groups = n_groups,
         n_terms = n_terms,
         df = df,
         REML = REML,
         n_lambda = length(lambda_prof),
         lambda_search = lambda_search,
         n_refine = lambda_search$n_refine,
         n_refine_rounds = lambda_search$n_refine_rounds,
         ridge = ridge,
         chol_tol = chol_tol,
         m = m),
    class = "vw_fastlmm_template")
}


#' @title Build the vertex-independent quantities for one variance ratio
#'
#' @description
#' For a candidate \eqn{\lambda}, forms \eqn{A(\lambda)}, factorizes it, and
#' returns the pieces that the per-chunk solver needs. None of this depends on
#' the brain data, so it is computed once per \eqn{\lambda} rather than once per
#' vertex.
#'
#' @param lambda Candidate variance ratio \eqn{\tau^2/\sigma^2}.
#' @param XtX The \eqn{p \times p} cross-product of the design matrix.
#' @param G The \eqn{p \times K} matrix of group sums of the design rows.
#' @param n_per_group Integer vector of group sizes.
#' @param ridge,chol_tol See [precompile_fastlmm()].
#'
#' @returns A `list` with `lambda`, the group weights `w`, the Cholesky factor
#'   `R`, `Ainv_diag`, `logdetA` and `logdetV`; or `NULL` when
#'   \eqn{A(\lambda)} is not positive-definite, i.e. the model is not
#'   identifiable at this variance ratio.
#'
#' @keywords internal
#' @noRd
.fastlmm_lambda_profile <- function(lambda, XtX, G, n_per_group,
                                    ridge = 0, chol_tol = 1e-12) {

  p <- nrow(XtX)

  # Per-group shrinkage weight
  w <- lambda / (1 + n_per_group * lambda)

  # A(lambda) = X'X - sum_k w_k G[,k] G[,k]'
  Amat <- XtX - tcrossprod(G * rep(w, each = p), G)

  if (ridge > 0) Amat <- Amat + diag(ridge, p)

  Rmat <- vw_chol(Amat, tol = chol_tol)

  if (is.null(Rmat)) return(NULL)

  list(lambda = lambda,
       w = w,
       R = Rmat,
       # G scaled by the group weights, so the per-chunk solve is one product
       GW = G * rep(w, each = p),
       Ainv_diag = diag(chol2inv(Rmat)),
       logdetA = 2 * sum(log(diag(Rmat))),
       logdetV = sum(log1p(n_per_group * lambda)))
}


#' @title Solve the fast LMM at one variance ratio, for a set of vertices
#'
#' @param lp A lambda profile, see `.fastlmm_lambda_profile()`.
#' @param XtY The \eqn{p \times V} cross-product of the design and the outcome.
#' @param S The \eqn{K \times V} group sums of the outcome.
#' @param YtY Length-\eqn{V} vector of outcome sums of squares.
#' @param REML,df See [precompile_fastlmm()].
#'
#' @returns A `list` with the `beta` estimates, the residual sum of squares `Q`
#'   in the \eqn{V} metric, and the profile log-likelihood `logLL`.
#'
#' @keywords internal
#' @noRd
.fastlmm_eval <- function(lp, XtY, S, YtY, REML, df) {

  p <- nrow(XtY)
  w <- lp$w

  # B(lambda) = X'Y - sum_k w_k G[,k] (1'Y_k) ... G is folded into the caller's
  # XtY offset below, so this takes the already-scaled group sums
  Bmat <- XtY - lp$GW %*% S                             # p x V

  # C(lambda) = Y'Y - sum_k w_k (1'Y_k)^2
  Cvec <- YtY - colSums(w * S * S)                      # V

  beta <- vw_chol_solve(lp$R, Bmat)                     # p x V

  Q <- Cvec - colSums(beta * Bmat)
  Q[Q <= 0 | !is.finite(Q)] <- NA_real_

  list(beta = beta, Q = Q, Bmat = Bmat,
       logLL = vw_logLL(REML = REML, df = df, Q = Q, lp$logdetV, lp$logdetA))
}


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
#' @returns An object of class `vw_lambda_search`: a `list` with `grid`,
#'   `n_refine` and `n_refine_rounds`.
#'
#' @seealso [run_vw_fastlmm()], [run_vw_fed_aggr()].
#'
#' @examples
#' vw_lambda_search()
#'
#' # Grid only, no refinement
#' vw_lambda_search(n_refine_rounds = 0)
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
vw_lambda_search <- function(grid = c(0, 10^seq(-6, 2, length.out = 40)),
                             n_refine = 8L,
                             n_refine_rounds = 2L) {

  check_numeric_param(n_refine, integer = TRUE, lower = 0, upper = 1000)
  check_numeric_param(n_refine_rounds, integer = TRUE, lower = 0, upper = 20)

  structure(
    list(grid = check_lambda_grid(grid),
         n_refine = as.integer(n_refine),
         n_refine_rounds = as.integer(n_refine_rounds)),
    class = "vw_lambda_search")
}


#' @title Print the variance-ratio search settings
#'
#' @param x A `vw_lambda_search` object.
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
print.vw_lambda_search <- function(x, ...) {

  refining <- x$n_refine > 0L && x$n_refine_rounds > 0L

  cli::cli_text("{.cls vw_lambda_search}")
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


#' @title Summarize the variance-ratio search settings for the model summary
#'
#' @description
#' Flattens a [vw_lambda_search()] object into the few scalars worth recording
#' in `<hemi>.<measure>.model.summary.yml`. The grid itself is described rather
#' than written out, since it can hold hundreds of values.
#'
#' @param lambda_search A `vw_lambda_search` object.
#'
#' @returns A named `list`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
.lambda_search_summary <- function(lambda_search) {

  grid <- lambda_search$grid

  list('n_grid' = length(grid),
       'grid_range' = c(min(grid), max(grid)),
       'n_refine' = lambda_search$n_refine,
       'n_refine_rounds' = lambda_search$n_refine_rounds)
}


#' @title Search for the best variance ratio, per vertex
#'
#' @description
#' Finds the \eqn{\lambda} that maximizes the profile (RE)ML likelihood at
#' every vertex: first over a coarse grid, then by narrowing the bracket around
#' each winner.
#'
#' This is shared by [chunk_fastlmm()] (participants as groups) and
#' [chunk_dlmm()] (study sites as groups): the two differ only in how they
#' assemble the sufficient statistics, not in how \eqn{\lambda} is found.
#'
#' @param XtY The \eqn{p \times V} cross-product of design and outcome.
#' @param S The \eqn{K \times V} group sums of the outcome.
#' @param YtY Length-\eqn{V} vector of outcome sums of squares.
#' @param lambda_prof Pre-computed profiles for the coarse grid, see
#'   `.fastlmm_lambda_profile()`.
#' @param XtX,G,n_per_group The design cross-product, group sums and group
#'   sizes, needed to build profiles at new \eqn{\lambda} values.
#' @param REML,df See [precompile_fastlmm()].
#' @param n_refine,n_refine_rounds Refinement settings, see
#'   [vw_lambda_search()].
#' @param ridge,chol_tol See [precompile_fastlmm()].
#'
#' @details
#' The grid only has to find the right basin; the refinement pins down the
#' optimum. Each round brackets every vertex's current best \eqn{\lambda}
#' between its two neighbouring candidates and evaluates `n_refine` points
#' inside.
#'
#' There are two costs, and they scale differently. Vertices sharing a bracket
#' are evaluated together, and those sets partition the chunk, so the
#' *per-vertex* work is about `n_refine` full-chunk evaluations per round
#' whatever the number of brackets. The \eqn{A(\lambda)} factorizations are
#' not: each candidate \eqn{\lambda} needs its own, once per bracket, so a
#' round costs `n_refine` times the number of distinct \eqn{\lambda} values
#' currently in play — and that number grows with every round, since each
#' bracket splits. This is why `n_refine_rounds` is cheap but not free, and why
#' the two knobs are separate (see [vw_lambda_search()]).
#'
#' Without any refinement the estimate is only as good as the grid, which shows
#' up as a several-percent error on the variance components. There is no point
#' resolving \eqn{\lambda} far below its own sampling uncertainty though: with
#' \eqn{K} groups that is of order \eqn{\sqrt{2/K}}, i.e. tens of percent, so
#' two rounds is already orders of magnitude inside it.
#'
#' @returns A `list` with, per vertex, the chosen `lambda`, the `beta`
#'   estimates, the residual sum of squares `Q` in the \eqn{V} metric, and the
#'   attained `logLL`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
.lambda_search <- function(XtY, S, YtY, lambda_prof, XtX, G, n_per_group,
                           REML = TRUE, df,
                           n_refine = 8L, n_refine_rounds = 2L,
                           ridge = 0, chol_tol = 1e-12) {

  p <- nrow(XtY)
  n_vert <- ncol(XtY)

  ll_best <- rep(-Inf, n_vert)
  lam_best <- rep(NA_real_, n_vert)
  beta_best <- matrix(NA_real_, p, n_vert)
  Q_best <- rep(NA_real_, n_vert)

  # Fold one evaluation into the running best, for the vertices in `sel`
  take_better <- function(ev, lambda, sel) {
    better <- which(is.finite(ev$logLL) & ev$logLL > ll_best[sel])
    if (!length(better)) return(invisible(NULL))
    idx <- sel[better]
    ll_best[idx] <<- ev$logLL[better]
    lam_best[idx] <<- lambda
    beta_best[, idx] <<- ev$beta[, better, drop = FALSE]
    Q_best[idx] <<- ev$Q[better]
    invisible(NULL)
  }

  grid_lambda <- vapply(lambda_prof, `[[`, numeric(1), "lambda")
  n_grid <- length(grid_lambda)
  all_verts <- seq_len(n_vert)

  # ---- Stage 1: the coarse grid --------------------------------------------
  for (j in seq_len(n_grid)) {
    ev <- .fastlmm_eval(lambda_prof[[j]], XtY = XtY, S = S, YtY = YtY,
                        REML = REML, df = df)
    take_better(ev, grid_lambda[j], all_verts)
  }

  # ---- Stage 2: narrow the bracket -----------------------------------------
  if (n_refine > 0L && n_refine_rounds > 0L) {

    pos <- match(lam_best, grid_lambda)
    lo_v <- grid_lambda[pmax(pos - 1L, 1L)]
    hi_v <- grid_lambda[pmin(pos + 1L, n_grid)]

    for (round in seq_len(n_refine_rounds)) {

      # Vertices sharing a best lambda also share a bracket
      for (lam in sort(unique(stats::na.omit(lam_best)))) {

        sel <- which(lam_best == lam)
        if (!length(sel)) next

        lo <- lo_v[sel[1]]
        hi <- hi_v[sel[1]]
        if (!is.finite(lo) || !is.finite(hi) || !(hi > lo)) next

        # Log-spaced inside the bracket, except where it touches lambda = 0
        cand <- if (lo <= 0) {
          seq(0, hi, length.out = n_refine + 2L)
        } else {
          exp(seq(log(lo), log(hi), length.out = n_refine + 2L))
        }

        fine <- cand[-c(1L, length(cand))]   # endpoints already evaluated

        XtY_s <- XtY[, sel, drop = FALSE]
        S_s <- S[, sel, drop = FALSE]
        YtY_s <- YtY[sel]

        for (lam_f in fine) {

          lp_f <- .fastlmm_lambda_profile(lam_f, XtX = XtX, G = G,
                                          n_per_group = n_per_group,
                                          ridge = ridge, chol_tol = chol_tol)
          if (is.null(lp_f)) next

          ev <- .fastlmm_eval(lp_f, XtY = XtY_s, S = S_s, YtY = YtY_s,
                              REML = REML, df = df)
          take_better(ev, lam_f, sel)
        }

        # The next round brackets whatever won, within this round's candidates.
        # NOTE: `lam` (the value this group came in with) has to be in the
        # candidate list. It usually wins -- a reasonably dense grid already
        # lands near the optimum -- and if it is missing then `match()` below
        # returns NA, the bracket becomes NA, and every later round is silently
        # skipped. That made `n_refine_rounds > 1` a no-op.
        all_cand <- sort(unique(c(lo, lam, fine, hi)))
        where <- match(lam_best[sel], all_cand)
        lo_v[sel] <- all_cand[pmax(where - 1L, 1L)]
        hi_v[sel] <- all_cand[pmin(where + 1L, length(all_cand))]
      }
    }
  }

  list(lambda = lam_best, beta = beta_best, Q = Q_best, logLL = ll_best)
}


#' @title Sum the rows of a matrix within groups
#'
#' @param X Numeric matrix with one row per observation.
#' @param group Integer vector of group indices, values in `1:n_groups`.
#' @param n_groups Number of groups.
#'
#' @returns An `n_groups` x `ncol(X)` matrix whose row `k` holds the column sums
#'   of the rows of `X` in group `k`.
#'
#' @details
#' This is the natural orientation of [rowsum()], which is what the per-chunk
#' solver wants for the outcome (`K` x `n_vertices`); the design matrix is
#' transposed once in [precompile_fastlmm()] instead.
#'
#' `rowsum()` orders its result by `sort(unique(group))`, which for a contiguous
#' integer index is simply `1:n_groups`. That is cheap to verify and is checked
#' here rather than assumed, because a silent mis-ordering would attach each
#' group's sum to the wrong group.
#'
#' @keywords internal
#' @noRd
.rowsum_by_group <- function(X, group, n_groups) {

  out <- rowsum(X, group = group, reorder = TRUE)

  if (nrow(out) != n_groups) {
    vw_error("Group index is not contiguous: expected {.val {n_groups}} groups,
             found {.val {nrow(out)}}.")
  }

  if (!identical(rownames(out), as.character(seq_len(n_groups)))) {
    out <- out[as.character(seq_len(n_groups)), , drop = FALSE]
  }

  dimnames(out) <- NULL
  out
}


#' @title Fit the fast LMM for a whole chunk of vertices
#'
#' @description
#' Solves the single-random-intercept model for many vertices at once, using the
#' quantities pre-computed by [precompile_fastlmm()], and pools the results
#' across imputed datasets with Rubin's rules.
#'
#' @param Y Numeric matrix of brain data: one **row per observation** (already
#'   restricted and ordered to `template$keep`) and one **column per vertex**.
#' @param template A `vw_fastlmm_template`, see [precompile_fastlmm()].
#' @param pvalue_method Either `"t"` (default, using the residual degrees of
#'   freedom) or `"t-as-z"` (normal approximation, as [run_vw_lmm()] uses).
#' @param min_pvalue Numeric lower bound for p-values, to avoid
#'   \eqn{-\log_{10}(0) = \infty}. Default: `2^-149`.
#'
#' @details
#' For every candidate \eqn{\lambda} the chunk is solved in closed form (see the
#' top of this file), the profile (RE)ML log-likelihood is evaluated, and the
#' maximising \eqn{\lambda} is selected **per vertex** with [max.col()].
#' Vertices that end up sharing a \eqn{\lambda} are then finished together, so
#' each Cholesky factor is reused rather than recomputed.
#'
#' Note that \eqn{\lambda} is chosen from the grid, so it is discrete. With the
#' default grid that is a fine resolution on the variance *ratio*, and the
#' fixed-effect estimates are far less sensitive to it than the variance
#' components are.
#'
#' Residuals are returned **conditional** on the fitted random intercept, i.e.
#' at the \eqn{\sigma^2} level, since that is what the smoothness estimate
#' (`mris_fwhm`) should see. The random intercept is the best linear unbiased
#' predictor \eqn{\hat u_k = w_k \sum_{i \in k} (y_i - x_i'\hat\beta)}.
#'
#' @returns A named `list` of matrices, each with one column per vertex:
#' \describe{
#'   \item{`coef`, `se`, `p`}{`n_terms` x `n_vertices` pooled estimates.}
#'   \item{`resid`}{`n_obs` x `n_vertices` conditional residuals.}
#'   \item{`mfit`}{5 x `n_vertices` fit statistics, see `FASTLMM_FIT_STATS`.}
#' }
#'
#' @seealso [precompile_fastlmm()], [vw_pool_fast()], [run_vw_fastlmm()].
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
chunk_fastlmm <- function(Y,
                          template,
                          pvalue_method = "t",
                          min_pvalue = 2^-149) {

  m <- template$m
  n <- template$n_obs
  p <- template$n_terms
  K <- template$n_groups
  df <- template$df
  group <- template$group
  n_vert <- ncol(Y)

  qhat <- vector("list", m)
  se <- vector("list", m)
  mfit <- vector("list", m)

  resid_sum <- NULL

  # Y'Y per vertex, shared by every lambda and every imputation
  YtY <- colSums(Y * Y)

  # Group sums of the outcome: S[k, v] = sum of Y[i, v] over i in group k
  S <- .rowsum_by_group(Y, group, K)                    # K x n_vert

  for (i in seq_len(m)) {

    fit <- template$fits[[i]]
    X <- fit$X
    G <- fit$G

    XtY <- crossprod(X, Y)                              # p x n_vert

    # Find the best variance ratio per vertex (grid, then refinement)
    best <- .lambda_search(XtY = XtY, S = S, YtY = YtY,
                           lambda_prof = fit$lambda_prof,
                           XtX = fit$XtX, G = G,
                           n_per_group = template$n_per_group,
                           REML = template$REML, df = df,
                           n_refine = template$n_refine,
                           n_refine_rounds = template$n_refine_rounds,
                           ridge = template$ridge,
                           chol_tol = template$chol_tol)

    lam_best <- best$lambda
    beta_best <- best$beta
    Q_best <- best$Q

    # ---- Finish: group the vertices by their chosen lambda -----------------
    coef_i <- matrix(NA_real_, p, n_vert)
    se_i <- matrix(NA_real_, p, n_vert)
    mfit_i <- matrix(NA_real_, length(FASTLMM_FIT_STATS), n_vert)
    resid_i <- matrix(NA_real_, n, n_vert)

    for (lam in sort(unique(stats::na.omit(lam_best)))) {

      sel <- which(lam_best == lam)

      lp <- .fastlmm_lambda_profile(lam, XtX = fit$XtX, G = G,
                                    n_per_group = template$n_per_group,
                                    ridge = template$ridge,
                                    chol_tol = template$chol_tol)
      if (is.null(lp)) next

      beta <- beta_best[, sel, drop = FALSE]
      sigma2 <- Q_best[sel] / df
      tau2 <- lam * sigma2

      coef_i[, sel] <- beta
      # Var(beta_hat) = sigma^2 A^-1
      se_i[, sel] <- sqrt(outer(lp$Ainv_diag, sigma2))

      # Marginal residuals, then subtract the predicted random intercept, so the
      # residuals returned are at the sigma^2 level (which is what the
      # smoothness estimate should see)
      r_marg <- Y[, sel, drop = FALSE] - X %*% beta
      u_hat <- lp$w * .rowsum_by_group(r_marg, group, K)        # K x n_sel
      resid_i[, sel] <- r_marg - u_hat[group, , drop = FALSE]

      # Log-likelihood with the constants restored, for a reportable AIC
      log_lik <- -0.5 * (df * log(2 * pi) + df * log(sigma2) + lp$logdetV +
                           if (template$REML) lp$logdetA else 0) - 0.5 * df

      mfit_i[, sel] <- rbind(lam,
                             lam / (1 + lam),               # ICC
                             sigma2,
                             tau2,
                             -2 * log_lik + 2 * (p + 2),    # AIC
                             deparse.level = 0)
    }

    qhat[[i]] <- coef_i
    se[[i]] <- se_i
    mfit[[i]] <- mfit_i
    resid_sum <- if (is.null(resid_sum)) resid_i else resid_sum + resid_i
  }

  pooled <- vw_pool_fast(qhat = qhat, se = se, m = m, df_com = df,
                         pvalue_method = pvalue_method,
                         min_pvalue = min_pvalue)

  list(coef = pooled$coef,
       se = pooled$se,
       p = pooled$p,
       resid = if (m == 1) resid_sum else resid_sum / m,
       mfit = if (m == 1) mfit[[1]] else Reduce(`+`, mfit) / m)
}
