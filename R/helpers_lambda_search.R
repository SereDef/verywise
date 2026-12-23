# =============================================================================
# Variance-ratio (lambda) search for the closed-form random-intercept LMM, and
# its settings (lambda_search_control()).
#
# `run_vw_lmm()` calls `lme4::lmer()` once per vertex: an optimizer run per
# vertex, which is general but slow. For the common
# `vw_thickness ~ ... + (1 | id)` model the solution can instead be written in
# closed form and vectorized over vertices, which is what `run_vw_fastlmm()`
# uses (and, with sites as groups, `run_vw_fed_aggr()`).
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
# With participant weights w_k (the pseudo-likelihood of `run_vw_fastlmm(weights
# = )`), every sum over groups is weighted by w_k: X'X, X'Y and Y'Y become
# X'WX, X'WY and Y'WY, the group shrinkage weight becomes w_k * lambda /
# (1 + n_k lambda), and log|V| becomes sum_k w_k log(1 + n_k lambda).
#
# The same algebra already powers the federated pipeline, where the groups are
# study sites (see `fit_chunk_fed()` in `helpers_fit_chunk.R`). The difference here is
# that groups are participants, so there are thousands rather than a handful:
# the per-group loop is replaced by matrix products over a p x K matrix of
# group sums.
#
# Exported:
#   lambda_search_control()
#   print.lambda_search_control()
# Internal:
#   compute_lambda_profile()
#   compute_lambda_profiles()
#   eval_fastlmm()
#   compute_loglik()
#   search_lambda()
#   summarize_lambda_search()
# =============================================================================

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
#'   in a bracket splits it into `n_refine + 1` pieces. The next bracket runs
#'   from the candidate below the round's winner to the candidate above it,
#'   i.e. two of those pieces, unless the previous winner is still the best
#'   (with an even `n_refine` it sits between two of the new points, giving a
#'   one-piece bracket). So one round shrinks the bracket by a factor between
#'   `(n_refine + 1) / 2` and `n_refine + 1`.
#' * `n_refine_rounds` is the *depth*: how many times that narrowing repeats.
#'
#' Precision is therefore multiplicative in the rounds, while the cost grows
#' only additively. That is why both are exposed: several rounds buy
#' resolution more cheaply than one very wide round. But each round gives up
#' up to a factor 2 (the two-piece bracket), so very narrow rounds
#' (`n_refine = 2`) are not the cheapest either.
#'
#' In the table, *bracket shrinkage* is the final bracket width relative to
#' the starting one (two steps of the default grid), as the median and range
#' over optima placed at random; *error* is the median and largest relative
#' error of \eqn{\hat\lambda} against the exact optimum (simulated with the
#' same bracketing rules). *Factorizations* counts the \eqn{A(\lambda)}
#' factorizations that dominate the work, measured on a 40-group, 200-vertex
#' problem (the count grows with every round because each bracket splits, so
#' it depends on the data):
#'
#' | `n_refine` | `n_refine_rounds` | bracket shrinkage | error of \eqn{\hat\lambda} | factorizations |
#' |---|---|---|---|---|
#' | 8 | 1 | 4.5x (4.5-9x) | 2.3% (max 5.4%) | 85 |
#' | 8 | 2 | 27x (20-81x) | 0.45% (max 1.2%) | 294 |
#' | 80 | 1 | 40x (40-81x) | 0.29% (max 0.58%) | 361 |
#' | 2 | 6 | 81x (27-729x) | 0.12% (max 0.88%) | 487 |
#' | 728 | 1 | 364x (364-729x) | 0.03% (max 0.06%) | 2399 |
#'
#' The default (`n_refine = 8`, `n_refine_rounds = 2`) is the second row. One more round (`n_refine_rounds = 3`) brings the
#' median error to about 0.08% (max 0.26%).
#'
#' \strong{When to change the defaults.}
#'
#' * `n_refine_rounds = 0` (or `n_refine = 0`) selects \eqn{\lambda} from
#'   `grid` alone. Faster, and the behaviour of `run_vw_fed_aggr()` before
#'   version 1.3.10, but it leaves a discretisation error of several percent on
#'   the variance components. Use it to reproduce an older run, or when you
#'   genuinely only need \eqn{\hat\beta} (the fixed effects are far less
#'   sensitive to \eqn{\lambda} than \eqn{\hat\tau^2} is).
#' * Raising them rarely matters. \eqn{\hat\lambda} has a sampling standard
#'   error of roughly \eqn{\sqrt{2/K}} with \eqn{K} groups: about
#'   4.5% with 1000 participants. The default search error (median 0.45%, at
#'   most 1.2%) is well inside that, and the fixed effects are much less
#'   sensitive to \eqn{\lambda} still. In very large samples, if you
#'   interpret the variance components (\eqn{\hat\tau^2}, ICC) vertex by
#'   vertex, `n_refine_rounds = 3` keeps the search error an order of
#'   magnitude below the sampling error.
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
lambda_search_control <- function(
  grid = c(0, 10^seq(-6, 2, length.out = 40)),
  n_refine = 8L,
  n_refine_rounds = 2L
) {
  check_numeric_param(n_refine, integer = TRUE, lower = 0, upper = 1000)
  check_numeric_param(n_refine_rounds, integer = TRUE, lower = 0, upper = 20)

  structure(
    list(
      grid = check_lambda_grid(grid),
      n_refine = as.integer(n_refine),
      n_refine_rounds = as.integer(n_refine_rounds)
    ),
    class = "lambda_search_control"
  )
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
#'
#' @export
#'
#' @noRd
print.lambda_search_control <- function(x, ...) {
  refining <- x$n_refine > 0L && x$n_refine_rounds > 0L

  cli::cli_text("{.cls lambda_search_control}")
  cli::cli_bullets(c(
    "*" = paste0(
      "grid:            ",
      length(x$grid),
      " values in [",
      signif(min(x$grid), 3),
      ", ",
      signif(max(x$grid), 3),
      "]"
    ),
    "*" = paste0("n_refine:        ", x$n_refine),
    "*" = paste0("n_refine_rounds: ", x$n_refine_rounds),
    "i" = if (refining) {
      paste0(
        "Narrows the grid bracket by about ",
        signif((x$n_refine + 1)^x$n_refine_rounds, 3),
        "x."
      )
    } else {
      "No refinement: lambda is taken from the grid."
    }
  ))

  invisible(x)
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
#' @param ridge,chol_tol See `precompile_fastlmm()`.
#' @param group_w Optional numeric vector of participant (group) weights, for
#'   the weighted pseudo-likelihood; `XtX` must then be the weighted
#'   \eqn{X'WX}. `NULL` (default) for the ordinary likelihood.
#'
#' @returns A `list` with `lambda`, the group weights `w`, the Cholesky factor
#'   `R`, `Ainv_diag`, `logdetA` and `logdetV`; or `NULL` when
#'   \eqn{A(\lambda)} is not positive-definite, i.e. the model is not
#'   identifiable at this variance ratio.
#'
#' @noRd
compute_lambda_profile <- function(
  lambda,
  XtX,
  G,
  n_per_group,
  ridge = 0,
  chol_tol = 1e-12,
  group_w = NULL
) {
  p <- nrow(XtX)
  gw <- group_w %||% 1

  # Per-group shrinkage weight (times the participant weight, if any)
  w <- gw * lambda / (1 + n_per_group * lambda)

  # A(lambda) = X'X - sum_k w_k G[,k] G[,k]'
  Amat <- XtX - tcrossprod(G * rep(w, each = p), G)

  if (ridge > 0) {
    Amat <- Amat + diag(ridge, p)
  }

  Rmat <- compute_chol(Amat, tol = chol_tol)

  if (is.null(Rmat)) {
    return(NULL)
  }

  list(
    lambda = lambda,
    w = w,
    R = Rmat,
    # G scaled by the group weights, so the per-chunk solve is one product
    GW = G * rep(w, each = p),
    Ainv_diag = diag(chol2inv(Rmat)),
    logdetA = 2 * sum(log(diag(Rmat))),
    logdetV = sum(gw * log1p(n_per_group * lambda))
  )
}


#' Profiles over a grid of variance ratios
#'
#' `compute_lambda_profile()` at each value of `grid`, dropping those where
#' the model is not identifiable.
#'
#' @param grid Numeric vector of candidate variance ratios.
#' @inheritParams compute_lambda_profile
#'
#' @returns A `list` of profiles, possibly empty.
#'
#' @noRd
compute_lambda_profiles <- function(
  grid,
  XtX,
  G,
  n_per_group,
  ridge = 0,
  chol_tol = 1e-12,
  group_w = NULL
) {
  profiles <- lapply(
    grid,
    compute_lambda_profile,
    XtX = XtX,
    G = G,
    n_per_group = n_per_group,
    ridge = ridge,
    chol_tol = chol_tol,
    group_w = group_w
  )
  Filter(Negate(is.null), profiles)
}


#' @title Solve the fast LMM at one variance ratio, for a set of vertices
#'
#' @param lp A lambda profile, see `compute_lambda_profile()`.
#' @param XtY The \eqn{p \times V} cross-product of the design and the outcome.
#' @param S The \eqn{K \times V} group sums of the outcome.
#' @param YtY Length-\eqn{V} vector of outcome sums of squares.
#' @param REML,df See `precompile_fastlmm()`.
#'
#' @returns A `list` with the `beta` estimates, the residual sum of squares `Q`
#'   in the \eqn{V} metric, and the profile log-likelihood `logLL`.
#'
#' @noRd
eval_fastlmm <- function(lp, XtY, S, YtY, REML, df) {
  p <- nrow(XtY)
  w <- lp$w

  # B(lambda) = X'Y - sum_k w_k G[,k] (1'Y_k) ... G is folded into the caller's
  # XtY offset below, so this takes the already-scaled group sums
  Bmat <- XtY - lp$GW %*% S # p x V

  # C(lambda) = Y'Y - sum_k w_k (1'Y_k)^2
  Cvec <- YtY - colSums(w * S * S) # V

  beta <- solve_chol(lp$R, Bmat) # p x V

  Q <- Cvec - colSums(beta * Bmat)
  Q[Q <= 0 | !is.finite(Q)] <- NA_real_

  list(
    beta = beta,
    Q = Q,
    Bmat = Bmat,
    logLL = compute_loglik(REML = REML, df = df, Q = Q, lp$logdetV, lp$logdetA)
  )
}


#' @title Profile (RE)ML log-likelihood for a single variance ratio
#'
#' @description
#' Computes the profile (RE)ML log-likelihood (up to constants) for a given
#' candidate \eqn{\lambda} and a vector of residual sum-of-squares values
#' \eqn{Q} across vertices. This is evaluated inside the \eqn{\lambda} grid
#' search to select the optimal variance ratio per vertex.
#'
#' @details
#' **REML** profile log-likelihood (constants dropped):
#' \deqn{\ell_{\text{REML}} = -\frac{1}{2} \left[ (N-p) \log\!\frac{Q}{N-p} + \log|V| + \log|A| \right]}
#'
#' **ML** profile log-likelihood (constants dropped):
#' \deqn{\ell_{\text{ML}} = -\frac{1}{2} \left[ N \log\!\frac{Q}{N} + \log|V| \right]}
#'
#' where \eqn{\log|V|} and \eqn{\log|A|} are the pre-computed log-determinants
#' passed as \code{logdetV} and \code{logdetA}.
#'
#' @param REML Logical. If \code{TRUE} (default), evaluate the REML objective;
#'   otherwise the ML objective.
#' @param df Integer. Degrees of freedom: \eqn{N - p} (REML) or \eqn{N} (ML).
#' @param Q Numeric vector of length \eqn{C} (chunk size). Residual sum of
#'   squares \eqn{Q = Y^\top V^{-1} Y - \hat\beta^\top X^\top V^{-1} Y} per vertex.
#'   Vertices with \code{Q <= 0} or non-finite values are pre-set to \code{NA}
#'   by the caller.
#' @param logdetV Numeric scalar. \eqn{\log |V(\lambda)|}, computed as
#'   \eqn{\sum_k \log(1 + n_k \lambda)}.
#' @param logdetA Numeric scalar. \eqn{\log |A(\lambda)|}, computed as
#'   \eqn{2 \sum_j \log R_{jj}} from the Cholesky factor.
#'
#' @return Numeric vector of length \eqn{C}; the profile log-likelihood value
#'   at this \eqn{\lambda} for each vertex in the chunk. Vertices with
#'   \code{NA} in \code{Q} propagate \code{NA}.
#'
#'
#' @noRd
compute_loglik <- function(REML = TRUE, df, Q, logdetV, logdetA) {
  if (REML) {
    # REML: -0.5 * [ (N-p)*log(Q/(N-p)) + sum log(1+n_i*lam) + log|A| ]

    logLL <- -0.5 * (df * log(Q / df) + logdetV + logdetA)
  } else {
    # ML: -0.5 * [ N*log(Q/N) + sum log(1+n_i*lam) ]

    logLL <- -0.5 * (df * log(Q / df) + logdetV)
  }

  logLL
}


#' @title Search for the best variance ratio, per vertex
#'
#' @description
#' Finds the \eqn{\lambda} that maximizes the profile (RE)ML likelihood at
#' every vertex: first over a coarse grid, then by narrowing the bracket around
#' each winner.
#'
#' This is shared by `fit_chunk_fastlmm()` (participants as groups) and
#' `fit_chunk_fed()` (study sites as groups): the two differ only in how they
#' assemble the sufficient statistics, not in how \eqn{\lambda} is found.
#'
#' @param XtY The \eqn{p \times V} cross-product of design and outcome.
#' @param S The \eqn{K \times V} group sums of the outcome.
#' @param YtY Length-\eqn{V} vector of outcome sums of squares.
#' @param lambda_prof Pre-computed profiles for the coarse grid, see
#'   `compute_lambda_profile()`.
#' @param XtX,G,n_per_group The design cross-product, group sums and group
#'   sizes, needed to build profiles at new \eqn{\lambda} values.
#' @param REML,df See `precompile_fastlmm()`.
#' @param n_refine,n_refine_rounds Refinement settings, see
#'   [lambda_search_control()].
#' @param ridge,chol_tol See `precompile_fastlmm()`.
#' @param group_w Optional participant weights, see `compute_lambda_profile()`.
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
#' currently in play - and that number grows with every round, since each
#' bracket splits. This is why `n_refine_rounds` is cheap but not free, and why
#' the two knobs are separate (see [lambda_search_control()]).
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
#'
#' @noRd
search_lambda <- function(
  XtY,
  S,
  YtY,
  lambda_prof,
  XtX,
  G,
  n_per_group,
  REML = TRUE,
  df,
  n_refine = 8L,
  n_refine_rounds = 2L,
  ridge = 0,
  chol_tol = 1e-12,
  group_w = NULL
) {
  p <- nrow(XtY)
  n_vert <- ncol(XtY)

  ll_best <- rep(-Inf, n_vert)
  lam_best <- rep(NA_real_, n_vert)
  beta_best <- matrix(NA_real_, p, n_vert)
  Q_best <- rep(NA_real_, n_vert)

  # Fold one evaluation into the running best, for the vertices in `sel`
  take_better <- function(ev, lambda, sel) {
    better <- which(is.finite(ev$logLL) & ev$logLL > ll_best[sel])
    if (!length(better)) {
      return(invisible(NULL))
    }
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
    ev <- eval_fastlmm(
      lambda_prof[[j]],
      XtY = XtY,
      S = S,
      YtY = YtY,
      REML = REML,
      df = df
    )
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
        if (!length(sel)) {
          next
        }

        lo <- lo_v[sel[1]]
        hi <- hi_v[sel[1]]
        if (!is.finite(lo) || !is.finite(hi) || !(hi > lo)) {
          next
        }

        # Log-spaced inside the bracket, except where it touches lambda = 0
        cand <- if (lo <= 0) {
          seq(0, hi, length.out = n_refine + 2L)
        } else {
          exp(seq(log(lo), log(hi), length.out = n_refine + 2L))
        }

        fine <- cand[-c(1L, length(cand))] # endpoints already evaluated

        XtY_s <- XtY[, sel, drop = FALSE]
        S_s <- S[, sel, drop = FALSE]
        YtY_s <- YtY[sel]

        for (lam_f in fine) {
          lp_f <- compute_lambda_profile(
            lam_f,
            XtX = XtX,
            G = G,
            n_per_group = n_per_group,
            ridge = ridge,
            chol_tol = chol_tol,
            group_w = group_w
          )
          if (is.null(lp_f)) {
            next
          }

          ev <- eval_fastlmm(
            lp_f,
            XtY = XtY_s,
            S = S_s,
            YtY = YtY_s,
            REML = REML,
            df = df
          )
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


#' @title Summarize the variance-ratio search settings for the model summary
#'
#' @description
#' Flattens a [lambda_search_control()] object into the few scalars worth recording
#' in `<hemi>.<measure>.model.summary.yml`. The grid itself is described rather
#' than written out, since it can hold hundreds of values.
#'
#' @param lambda_search A `lambda_search_control` object.
#'
#' @returns A named `list`.
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
summarize_lambda_search <- function(lambda_search) {
  grid <- lambda_search$grid

  list(
    'n_grid' = length(grid),
    'grid_range' = c(min(grid), max(grid)),
    'n_refine' = lambda_search$n_refine,
    'n_refine_rounds' = lambda_search$n_refine_rounds
  )
}
