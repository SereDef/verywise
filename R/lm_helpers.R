# Names of the model fit statistics stored by `run_vw_lm`: these are the rows
# of the `mfit` output matrix (in this order) and they are also used as the
# suffix of the corresponding .mgh files.
LM_FIT_STATS <- c("r2", "r2adj", "sigma", "aic")

# Pretty labels for LM_FIT_STATS (used in the printed / yaml summary)
LM_FIT_LABELS <- c(r2 = "R\u00b2",
                   r2adj = "Adjusted R\u00b2",
                   sigma = "Residual SD",
                   aic = "AIC")

#' @title Pre-compute the design matrices (and projections) for a vertex-wise
#'  linear model
#'
#' @description
#' For a single-level linear model, the design matrix \eqn{X} is identical at
#' every vertex: only the outcome changes. This means that the most expensive
#' parts of the ordinary least squares (OLS) solution can be computed **once**,
#' before the vertex-wise loop:
#'
#' \deqn{(X'WX)^{-1} \quad \text{and} \quad H = (X'WX)^{-1}X'W}
#'
#' Coefficients for any outcome are then obtained with a single matrix
#' multiplication \eqn{\hat{\beta} = HY}, where \eqn{Y} can hold *many*
#' vertices at once (one column per vertex). This is the key trick behind the
#' speed of [run_vw_lm()] (inherited from the `QDECR` package) and it makes the
#' linear model about two orders of magnitude faster than the
#' one-model-per-vertex strategy used in [run_vw_lmm()].
#'
#' @param formula A two-sided `formula` object. Only the right-hand side is
#'   used here (the left-hand side, i.e. the brain measure, is supplied at
#'   each vertex). Random-effect (`lme4`-style) terms are not allowed.
#' @param data_list A `list` of `data.frame` objects, typically constructed by
#'   [imp2list()]. Each element must contain all variables referenced by
#'   `formula`.
#' @param weights Either `NULL` (ordinary least squares), a numeric vector of
#'   observation weights with one element per row of each dataset, or a
#'   character string naming a column in each dataset that holds the weights.
#'   Weights must be strictly positive.
#' @param verbose Logical. If `TRUE`, emits a `cli` progress step.
#'
#' @returns An object of class `vw_lm_template`: a `list` with elements
#' \describe{
#'   \item{`X`}{List of `m` design matrices (`n_obs` x `n_terms`).}
#'   \item{`H`}{List of `m` projection matrices \eqn{(X'WX)^{-1}X'W}
#'     (`n_terms` x `n_obs`).}
#'   \item{`XtX_inv`}{List of `m` unscaled covariance matrices
#'     \eqn{(X'WX)^{-1}}.}
#'   \item{`dXtX`}{List of `m` numeric vectors: `diag(XtX_inv)`, used for
#'     standard errors.}
#'   \item{`w`}{List of `m` weight vectors (or `NULL` entries if unweighted).}
#'   \item{`sw`}{List of `m` weight sums, and `sum(log(w))` (for the AIC).}
#'   \item{`keep`}{Integer vector of the rows (observations) used in the model,
#'     i.e. those with complete data on all model variables.}
#'   \item{`n_obs`}{Number of observations actually used (`length(keep)`).}
#'   \item{`n_terms`, `df`}{Number of fixed-effect terms and residual degrees
#'     of freedom (`n_obs - n_terms`).}
#'   \item{`terms`}{Character vector of fixed-effect term names.}
#'   \item{`has_intercept`}{Logical, whether the model includes an intercept
#'     (determines how \eqn{R^2} is computed).}
#'   \item{`m`}{Number of (imputed) datasets.}
#' }
#'
#' @seealso [chunk_lm()], which consumes this object, and [run_vw_lm()] for the
#'  main interface.
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
precompile_lm <- function(formula,
                          data_list,
                          weights = NULL,
                          verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Pre-compute design matrices', spinner = TRUE)

  if (any(grepl("\\|", deparse(formula, width.cutoff = 500L)))) {
    vw_error(c("x" = "`formula` contains random-effect terms.",
               ">" = "Use {.fn run_vw_lmm} for (multi-level) mixed models."))
  }

  # Right-hand side only: the outcome is supplied vertex by vertex
  rhs_terms <- stats::delete.response(stats::terms(formula))

  m <- length(data_list)

  # 1. Model frames (observations with missing data are dropped) --------------
  frames <- lapply(data_list, function(imp) {

    mf <- stats::model.frame(rhs_terms, data = imp, na.action = stats::na.pass)

    w <- if (is.character(weights)) imp[[weights]] else weights

    complete <- stats::complete.cases(mf)
    if (!is.null(w)) complete <- complete & !is.na(w)

    list(mf = mf[complete, , drop = FALSE],
         keep = which(complete),
         w = if (is.null(w)) NULL else as.numeric(w[complete]))
  })

  keep <- frames[[1]]$keep

  if (!all(vapply(frames, function(f) identical(f$keep, keep), logical(1)))) {
    vw_error("Missing pattern is inconsistent across imputations.")
  }

  n_obs <- length(keep)

  if (n_obs == 0L) vw_error("No complete observations left to fit the model.")

  # 2. Design matrices and their projections ----------------------------------
  X <- lapply(frames, function(f) stats::model.matrix(rhs_terms, data = f$mf))

  term_names <- colnames(X[[1]])
  n_terms <- length(term_names)

  if (!all(vapply(X, function(x) identical(colnames(x), term_names), logical(1)))) {
    vw_error(c("x" = "The design matrix is not the same across imputations.",
               "i" = "This usually means a factor has different levels in
                      different imputed datasets."))
  }

  df <- n_obs - n_terms

  if (df <= 0L) {
    vw_error(c("x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."))
  }

  w_list <- lapply(frames, `[[`, "w")

  if (!is.null(w_list[[1]])) {
    bad_w <- vapply(w_list, function(w) any(!is.finite(w) | w <= 0), logical(1))
    if (any(bad_w)) {
      vw_error("`weights` must be strictly positive and finite.")
    }
  }

  XtX_inv <- vector("list", m)
  H <- vector("list", m)

  for (i in seq_len(m)) {

    Xi <- X[[i]]
    wi <- w_list[[i]]

    # Rank check: a rank-deficient X makes the OLS solution non-unique and
    # chol() below would fail with a cryptic error
    rank_i <- qr(if (is.null(wi)) Xi else Xi * sqrt(wi))$rank
    if (rank_i < n_terms) {
      vw_error(c("x" = "The design matrix is rank deficient
                        (rank {.val {rank_i}} < {.val {n_terms}} terms).",
                 ">" = "Check for collinear or constant predictors in your model:
                        {.or {.val {term_names}}}."))
    }

    XtWX <- if (is.null(wi)) crossprod(Xi) else crossprod(Xi * sqrt(wi))

    XtX_inv[[i]] <- chol2inv(chol(XtWX))

    # H = (X'WX)^-1 X'W  (n_terms x n_obs)
    Hi <- tcrossprod(XtX_inv[[i]], Xi)
    if (!is.null(wi)) Hi <- Hi * rep(wi, each = n_terms)

    H[[i]] <- Hi
  }

  if (verbose) cli::cli_progress_done()

  structure(
    list(X = X,
         H = H,
         XtX_inv = XtX_inv,
         dXtX = lapply(XtX_inv, diag),
         w = w_list,
         sw = lapply(w_list, function(w) if (is.null(w)) n_obs else sum(w)),
         slogw = lapply(w_list, function(w) if (is.null(w)) 0 else sum(log(w))),
         keep = keep,
         n_obs = n_obs,
         n_terms = n_terms,
         df = df,
         terms = term_names,
         has_intercept = attr(rhs_terms, "intercept") == 1L,
         m = m),
    class = "vw_lm_template")
}


#' @title Fit linear models for a whole chunk of vertices at once
#'
#' @description
#' Solves the (weighted) least squares problem for many vertices
#' simultaneously, using the quantities pre-computed by [precompile_lm()], and
#' pools the results across (imputed) datasets with Rubin's rules.
#'
#' Because every vertex shares the same design matrix, all vertices in a chunk
#' are fitted with a handful of matrix products rather than one model fit per
#' vertex. This is the `verywise` implementation of the approach used by
#' `QDECR::qdecr_fastlm`.
#'
#' @param Y Numeric matrix of outcomes, with one **row per observation** and one
#'   **column per vertex** (i.e. `template$n_obs` x `n_vertices_in_chunk`).
#'   Rows must already be restricted (and ordered) to `template$keep`.
#' @param template A `vw_lm_template` object, see [precompile_lm()].
#' @param cov_eff Optional integer vector of length two giving the indices of
#'   the two fixed-effect terms whose covariance should be extracted (used in
#'   simple slope analyses).
#' @param pvalue_method Either `"t"` (p-values from the t-distribution, using
#'   the exact residual degrees of freedom and, with multiple imputation, the
#'   Barnard-Rubin adjustment) or `"t-as-z"` (normal approximation, as used in
#'   [run_vw_lmm()]).
#' @param min_pvalue Numeric lower bound for p-values, to avoid
#'   \eqn{-\log_{10}(0) = \infty}. Default: `2^-149`.
#'
#' @returns A named `list` with one element per statistic. All matrices have one
#'  column per vertex in the chunk:
#' \describe{
#'   \item{`coef`, `se`, `p`}{`n_terms` x `n_vertices` pooled estimates,
#'     standard errors and p-values.}
#'   \item{`resid`}{`n_obs` x `n_vertices` residuals (averaged across imputed
#'     datasets).}
#'   \item{`mfit`}{4 x `n_vertices` fit statistics: \eqn{R^2}, adjusted
#'     \eqn{R^2}, residual standard deviation and AIC (averaged across imputed
#'     datasets).}
#'   \item{`cov`}{1 x `n_vertices` pooled covariance between the two terms in
#'     `cov_eff`, or `NULL`.}
#' }
#'
#' @seealso [precompile_lm()], [vw_pool_fast()], [run_vw_lm()].
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
chunk_lm <- function(Y,
                     template,
                     cov_eff = NULL,
                     pvalue_method = "t",
                     min_pvalue = 2^-149) {

  m <- template$m
  n <- template$n_obs
  p <- template$n_terms
  df <- template$df
  k <- ncol(Y)

  qhat <- vector("list", m)
  se <- vector("list", m)
  mfit <- vector("list", m)
  cov_w <- if (is.null(cov_eff)) NULL else vector("list", m)

  resid_sum <- NULL

  for (i in seq_len(m)) {

    wi <- template$w[[i]]

    # Coefficients: one matrix product for the whole chunk
    b <- template$H[[i]] %*% Y

    # Residuals
    r <- Y - template$X[[i]] %*% b

    # Residual sum of squares (per vertex)
    rss <- if (is.null(wi)) colSums(r * r) else colSums(wi * r * r)

    sigma2 <- rss / df

    qhat[[i]] <- b
    # SE = sqrt( diag((X'WX)^-1) * sigma^2 ): outer product over the chunk
    se[[i]] <- sqrt(tcrossprod(template$dXtX[[i]], sigma2))

    resid_sum <- if (is.null(resid_sum)) r else resid_sum + r

    # Model fit statistics -----------------------------------------------
    sw <- template$sw[[i]]

    if (template$has_intercept) {
      if (is.null(wi)) {
        tss <- colSums(Y * Y) - n * colMeans(Y)^2
      } else {
        ybar_w <- colSums(wi * Y) / sw
        tss <- colSums(wi * Y * Y) - sw * ybar_w^2
      }
    } else {
      tss <- if (is.null(wi)) colSums(Y * Y) else colSums(wi * Y * Y)
    }

    r2 <- 1 - rss / tss
    # Adjusted R2
    r2_adj <- 1 - (1 - r2) * (n - as.integer(template$has_intercept)) / df
    # Residual standard deviation
    sigma <- sqrt(sigma2)
    # AIC (same parametrization as stats::AIC on an `lm` object)
    log_lik <- 0.5 * (template$slogw[[i]] -
                        n * (log(2 * pi) + 1 - log(n) + log(rss)))
    aic <- -2 * log_lik + 2 * (p + 1)

    mfit[[i]] <- rbind(r2, r2_adj, sigma, aic, deparse.level = 0)

    # Covariance between two terms ---------------------------------------
    if (!is.null(cov_eff)) {
      cov_w[[i]] <- template$XtX_inv[[i]][cov_eff[1], cov_eff[2]] * sigma2
    }
  }

  # Pool across (imputed) datasets ----------------------------------------
  pooled <- vw_pool_fast(qhat = qhat, se = se, m = m, df_com = df,
                         pvalue_method = pvalue_method,
                         min_pvalue = min_pvalue)

  out <- list(coef = pooled$coef,
              se = pooled$se,
              p = pooled$p,
              # Average residuals across imputed datasets
              resid = if (m == 1) resid_sum else resid_sum / m,
              # Average fit statistics across imputed datasets
              mfit = if (m == 1) mfit[[1]] else Reduce(`+`, mfit) / m,
              cov = NULL)

  if (!is.null(cov_eff)) {
    if (m == 1) {
      out$cov <- matrix(cov_w[[1]], nrow = 1L)
    } else {
      # Within-imputation covariance
      ubar_cov <- Reduce(`+`, cov_w) / m
      # Between-imputation covariance
      e1 <- do.call(rbind, lapply(qhat, function(q) q[cov_eff[1], ]))
      e2 <- do.call(rbind, lapply(qhat, function(q) q[cov_eff[2], ]))
      e1 <- e1 - rep(colMeans(e1), each = m)
      e2 <- e2 - rep(colMeans(e2), each = m)
      b_cov <- colSums(e1 * e2) / (m - 1)

      out$cov <- matrix(ubar_cov + (1 + 1 / m) * b_cov, nrow = 1L)
    }
  }

  out
}


#' @title Vectorized pooling of linear model estimates across imputed datasets
#'
#' @description
#' Applies Rubin's rules to estimates and standard errors for many outcomes
#' (i.e. vertices) at once. This is the matrix equivalent of [vw_pool()], which
#' operates one vertex at a time.
#'
#' @param qhat A `list` of `m` matrices of point estimates
#'   (`n_terms` x `n_vertices`).
#' @param se A `list` of `m` matrices of standard errors, same dimensions as
#'   `qhat`.
#' @param m Integer, the number of (imputed) datasets.
#' @param df_com Residual degrees of freedom of the complete-data model. Used
#'   for the Barnard-Rubin degrees of freedom adjustment (see
#'   [barnard.rubin()]). Default: `Inf`.
#' @param pvalue_method Either `"t"` (default) or `"t-as-z"`, see [chunk_lm()].
#' @param min_pvalue Numeric lower bound for p-values. Default: `2^-149`.
#'
#' @returns A `list` with the pooled `coef`, `se`, `t` and `p` matrices (and the
#'   degrees of freedom `df` used for the p-values).
#'
#' @references
#' Rubin, D.B. (1987). *Multiple Imputation for Nonresponse in Surveys*.
#' New York: John Wiley and Sons.
#'
#' Barnard, J. and Rubin, D.B. (1999). Small sample degrees of freedom with
#' multiple imputation. *Biometrika*, 86, 948-955.
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
vw_pool_fast <- function(qhat,
                         se,
                         m = length(qhat),
                         df_com = Inf,
                         pvalue_method = "t",
                         min_pvalue = 2^-149) {

  if (m == 1L) {

    coef <- qhat[[1]]
    se_p <- se[[1]]
    df <- df_com

  } else {

    # Pooled coefficient
    coef <- Reduce(`+`, qhat) / m
    # Within-imputation variance (mean squared SE)
    ubar <- Reduce(`+`, lapply(se, function(s) s * s)) / m
    # Between-imputation variance
    b <- Reduce(`+`, lapply(qhat, function(q) (q - coef)^2)) / (m - 1)
    # Total variance
    tvar <- ubar + (1 + 1 / m) * b

    se_p <- sqrt(tvar)

    # Barnard-Rubin adjusted degrees of freedom
    df <- barnard.rubin(lambda = (1 + 1 / m) * b / tvar, m = m, dfcom = df_com)
  }

  tval <- coef / se_p

  pval <- if (pvalue_method == "t-as-z") {
    2 * stats::pnorm(-abs(tval))
  } else {
    2 * stats::pt(-abs(tval), df = df)
  }

  # pt() / pnorm() drop the dim attribute when `df` is a matrix
  dim(pval) <- dim(tval)

  pval[pval < min_pvalue] <- min_pvalue

  list(coef = coef, se = se_p, t = tval, p = pval, df = df)
}
