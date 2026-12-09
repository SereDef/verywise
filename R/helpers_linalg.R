# =============================================================================
# Linear algebra shared by the closed-form fitters: Cholesky factorisation and
# solves, batched symmetric inverses and row sums by group.
#
# Internal:
#   compute_chol()
#   solve_chol()
#   invert_sym_batched()
#   sum_rows_by_group()
#   compute_wls_proj()
#   aggregate_scores()
#   compute_robust_var()
# =============================================================================

#' @title Robust Cholesky decomposition with positive-definiteness check
#'
#' @description
#' A safe wrapper around \code{\link[base]{chol}} that returns \code{NULL}
#' instead of throwing an error when the input matrix \code{A} is not
#' numerically positive-definite (PD). An additional near-singularity check
#' rejects decompositions whose smallest diagonal pivot falls below
#' \code{tol}, preventing numerically unstable downstream solves.
#'
#' @param A Numeric square matrix. Should be symmetric PD (e.g. a Hessian
#'   \eqn{X^\top V^{-1} X}).
#' @param tol Numeric. Minimum acceptable diagonal pivot. Default: \code{1e-12}.
#'
#' @return The upper-triangular Cholesky factor \eqn{R} such that
#'   \eqn{R^\top R = A}, or \code{NULL} if \code{A} is not sufficiently PD.
#'
#'
#' @noRd
compute_chol <- function(A, tol = 1e-12) {
  R <- tryCatch(chol(A), error = function(e) NULL)

  # Failure: A is not PD ("Error: leading minor of order ... is not positive definite")
  if (is.null(R)) {
    return(NULL)
  }

  # Extract the diagonal elements of the computed factor R
  d <- diag(R)

  # Check for:
  #  - empty matrices (edge case)
  #  - Inf or NaN values, which indicate numerical instability
  #  - Near-singularity. Even if chol() succeeds, very small diagonal entries imply the
  #    matrix is nearly singular (condition number is high). If the smallest pivot is
  #    below tol (default 1e-12), treat the decomposition as failed to avoid numerical
  #    errors in downstream inverse calculations
  if (length(d) == 0L || any(!is.finite(d)) || min(d) < tol) {
    return(NULL)
  }

  # Happy path
  R
}


#' @title Solve a linear system given a Cholesky factor
#'
#' @description
#' Solves \eqn{A X = B} for \eqn{X} given the upper-triangular Cholesky factor
#' \eqn{R} of \eqn{A} (i.e. \eqn{R^\top R = A}), using forward and backward
#' substitution. This is numerically preferable to forming \eqn{A^{-1}} explicitly.
#'
#' @param R Upper-triangular matrix. Cholesky factor of \eqn{A} as returned by
#'   \code{compute_chol} or \code{\link[base]{chol}}.
#' @param B Numeric matrix (or vector). Right-hand side; must have the same
#'   number of rows as \code{R}.
#'
#' @return Numeric matrix \eqn{X = A^{-1} B} of the same dimensions as \code{B}.
#'
#'
#' @noRd
solve_chol <- function(R, B) {
  # Solve A X = B given chol(A)=R'R; base R: chol2inv(R) %*% B is ok for small p.
  # Use forwardsolve/backsolve for better numeric behavior.
  y <- forwardsolve(t(R), B, upper.tri = FALSE, transpose = FALSE)
  backsolve(R, y, upper.tri = TRUE, transpose = FALSE)
}


#' @title Invert many small symmetric matrices at once
#'
#' @param S A `q` x `q` list-matrix whose elements are numeric vectors (one
#'   value per vertex), i.e. one `q` x `q` matrix per vertex.
#'
#' @returns The inverses, in the same format. Vertices whose matrix contains
#'   `NA` or is singular get `NA`.
#'
#' @noRd
invert_sym_batched <- function(S) {
  q <- nrow(S)
  out <- matrix(list(), q, q)

  if (q == 1L) {
    out[[1, 1]] <- 1 / S[[1, 1]]
    return(out)
  }

  if (q == 2L) {
    a <- S[[1, 1]]
    b <- S[[1, 2]]
    d <- S[[2, 2]]
    det <- a * d - b * b
    det[!(det > 0)] <- NA_real_ # S is positive definite unless degenerate
    out[[1, 1]] <- d / det
    out[[2, 2]] <- a / det
    out[[1, 2]] <- out[[2, 1]] <- -b / det
    return(out)
  }

  # General case: one small solve per vertex (q >= 3 brain terms is rare)
  k <- length(S[[1, 1]])
  arr <- array(unlist(S), dim = c(k, q, q))
  inv <- array(NA_real_, dim = c(k, q, q))

  for (v in seq_len(k)) {
    Sv <- arr[v, , ]
    if (all(is.finite(Sv))) {
      inv[v, , ] <- tryCatch(solve(Sv), error = function(e) NA_real_)
    }
  }

  for (j in seq_len(q)) {
    for (l in seq_len(q)) {
      out[[j, l]] <- inv[, j, l]
    }
  }

  out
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
#' This is the natural orientation of `rowsum()`, which is what the per-chunk
#' solver wants for the outcome (`K` x `n_vertices`); the design matrix is
#' transposed once in `precompile_fastlmm()` instead.
#'
#' `rowsum()` orders its result by `sort(unique(group))`, which for a contiguous
#' integer index is simply `1:n_groups`. That is cheap to verify and is checked
#' here rather than assumed, because a silent mis-ordering would attach each
#' group's sum to the wrong group.
#'
#' @noRd
sum_rows_by_group <- function(X, group, n_groups) {
  out <- rowsum(X, group = group, reorder = TRUE)

  if (nrow(out) != n_groups) {
    vw_error(
      "Group index is not contiguous: expected {.val {n_groups}} groups,
             found {.val {nrow(out)}}."
    )
  }

  if (!identical(rownames(out), as.character(seq_len(n_groups)))) {
    out <- out[as.character(seq_len(n_groups)), , drop = FALSE]
  }

  dimnames(out) <- NULL
  out
}


#' Weighted least squares projection of a design matrix
#'
#' @param X Design matrix (`n_obs` x `p`), of full column rank.
#' @param w Optional vector of observation weights.
#'
#' @returns A `list` with the unscaled covariance `XtX_inv`,
#'   \eqn{(X'WX)^{-1}}, and the projection `H`, \eqn{(X'WX)^{-1}X'W}
#'   (`p` x `n_obs`), so that \eqn{\hat{\beta} = HY}.
#'
#' @noRd
compute_wls_proj <- function(X, w = NULL) {
  Xw <- if (is.null(w)) X else X * sqrt(w)
  XtX_inv <- chol2inv(chol(crossprod(Xw)))
  H <- tcrossprod(XtX_inv, X)
  if (!is.null(w)) {
    H <- H * rep(w, each = ncol(X))
  }
  list(XtX_inv = XtX_inv, H = H)
}


#' @title Sum per-observation scores within clusters
#'
#' @param x An `n_obs` x `n_vertices` score matrix.
#' @param spec The robust standard error settings, see `make_robust_spec()`.
#'
#' @returns `x` itself without clusters, otherwise an `n_clusters` x
#'   `n_vertices` matrix of cluster sums.
#'
#' @noRd
aggregate_scores <- function(x, spec) {
  if (is.null(spec$cluster)) {
    x
  } else {
    sum_rows_by_group(x, spec$cluster, spec$n_clusters)
  }
}


#' @title Robust (sandwich) variance from per-observation scores
#'
#' @description
#' For a linear estimator \eqn{\hat\beta_j - \beta_j = \sum_i h_{ji}
#' \varepsilon_i}, the sandwich variance is \eqn{\sum_i (h_{ji} e_i)^2}, or,
#' with clusters, \eqn{\sum_c (\sum_{i \in c} h_{ji} e_i)^2}, times a
#' finite-sample factor.
#'
#' @param scores An `n_obs` x `n_vertices` matrix of \eqn{h_{ji} e_i}.
#' @param scores_b Optional second score matrix, for a covariance.
#' @param spec The robust standard error settings, see `make_robust_spec()`.
#' @param aggregated Logical: are the scores already summed within clusters
#'   (`aggregate_scores()`)?
#'
#' @returns A numeric vector, one (co)variance per vertex.
#'
#' @noRd
compute_robust_var <- function(
  scores,
  spec,
  scores_b = NULL,
  aggregated = FALSE
) {
  if (!aggregated) {
    scores <- aggregate_scores(scores, spec)
    if (!is.null(scores_b)) scores_b <- aggregate_scores(scores_b, spec)
  }
  colSums(scores * (scores_b %||% scores)) * spec$adj
}
