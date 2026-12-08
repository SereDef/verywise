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
#' @param formula A two-sided `formula` object. When the brain measure is the
#'   outcome, only the right-hand side is used here (the left-hand side, i.e.
#'   the brain measure, is supplied at each vertex). When a `vw_` brain measure
#'   is on the right-hand side instead (brain as exposure, e.g.
#'   `bmi ~ vw_thickness + age`), a `vw_lm_bx_template` is returned: see
#'   [chunk_lm_bx()]. Random-effect (`lme4`-style) terms are not allowed.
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

  # Brain as exposure: the design matrix changes from vertex to vertex, which
  # needs a different (Frisch-Waugh-Lovell) template
  brain <- vw_brain_role(formula)

  if (brain$role == "exposure") {
    template <- .precompile_lm_bx(formula, data_list = data_list,
                                  weights = weights, brain_var = brain$var)
    if (verbose) cli::cli_progress_done()
    return(template)
  }

  # Right-hand side only: the outcome is supplied vertex by vertex
  rhs_terms <- stats::delete.response(stats::terms(formula))

  m <- length(data_list)

  # 1. Model frames (observations with missing data are dropped) --------------
  frames <- .lm_frames(rhs_terms, data_list = data_list, weights = weights)

  keep <- frames$keep
  n_obs <- length(keep)

  # 2. Design matrices and their projections ----------------------------------
  X <- lapply(frames$mf, function(mf) stats::model.matrix(rhs_terms, data = mf))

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

  w_list <- frames$w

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


#' @title Model frames shared by the linear model templates
#'
#' @description
#' Builds one model frame per (imputed) dataset, keeping only observations with
#' complete data on the model variables (and weights), and validates that the
#' missing data pattern is the same across imputations and that the weights
#' are strictly positive.
#'
#' @param tt A `terms` object.
#' @param data_list A `list` of `data.frame`s.
#' @param weights `NULL`, a numeric vector, or the name of a weights column.
#'
#' @returns A `list` with the complete-case model frames `mf` (one per
#'   dataset), the row indices `keep` used, and the weights `w` (one vector,
#'   or `NULL`, per dataset).
#'
#' @keywords internal
#' @noRd
.lm_frames <- function(tt, data_list, weights = NULL) {

  frames <- lapply(data_list, function(imp) {

    mf <- stats::model.frame(tt, data = imp, na.action = stats::na.pass)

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

  if (length(keep) == 0L) vw_error("No complete observations left to fit the model.")

  w_list <- lapply(frames, `[[`, "w")

  if (!is.null(w_list[[1]])) {
    bad_w <- vapply(w_list, function(w) any(!is.finite(w) | w <= 0), logical(1))
    if (any(bad_w)) {
      vw_error("`weights` must be strictly positive and finite.")
    }
  }

  list(mf = lapply(frames, `[[`, "mf"), keep = keep, w = w_list)
}


#' @title Pre-compute a vertex-wise linear model with the brain as exposure
#'
#' @description
#' Template for models such as `bmi ~ vw_thickness * sex + age`, where the
#' outcome is a phenotype (the same at every vertex) and the brain measure
#' enters the design matrix. Only the brain-dependent columns change from
#' vertex to vertex, so the design is split into
#'
#' * \eqn{Z} (`n_obs` x `p`): the columns that do not involve the brain, the
#'   same at every vertex, and
#' * \eqn{B_v = x_v \circ D} (`n_obs` x `q`): the brain-dependent columns at
#'   vertex \eqn{v}, i.e. the brain data \eqn{x_v} times a fixed "modifier"
#'   matrix \eqn{D} (a column of ones for the main effect, the moderator for an
#'   interaction).
#'
#' By the Frisch-Waugh-Lovell theorem everything that involves \eqn{Z} alone
#' (its projection, the residualised outcome \eqn{\tilde{y}}) is computed here,
#' **once**; [chunk_lm()] then only needs a `q` x `q` solve per vertex.
#'
#' \eqn{D} and \eqn{Z} are read straight from `model.matrix()`, evaluated with
#' the brain set to 0, 1 and 2. This handles any linear use of the brain measure
#' (main effects and interactions with numeric or factor moderators) and
#' rejects non-linear transformations (`log()`, `poly()`, `I(x^2)`, `scale()`,
#' ...), for which the design cannot be written as \eqn{x_v \circ D}.
#'
#' @inheritParams precompile_lm
#' @param brain_var Name of the brain measure variable (e.g. `"vw_thickness"`).
#'
#' @returns An object of class `c("vw_lm_bx_template", "vw_lm_template")`.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#' @noRd
.precompile_lm_bx <- function(formula, data_list, weights = NULL, brain_var) {

  tt <- stats::terms(formula)
  rhs_terms <- stats::delete.response(tt)

  m <- length(data_list)

  # Placeholder for the brain measure: only where it enters the design matters
  # here, its values are supplied vertex by vertex. NOTE: it is not constant,
  # so that transformations like `poly()` reach the linearity check below
  # (and fail there, with an informative message)
  data_list <- lapply(data_list, function(d) {
    d[[brain_var]] <- as.numeric(seq_len(nrow(d)))
    d
  })

  # 1. Model frames: the (phenotype) outcome is part of the complete cases ----
  frames <- .lm_frames(tt, data_list = data_list, weights = weights)

  keep <- frames$keep
  n_obs <- length(keep)
  w_list <- frames$w

  y_list <- lapply(frames$mf, function(mf) {
    y <- stats::model.response(mf)
    if (!is.numeric(y) || !is.null(dim(y))) {
      vw_error(c("x" = "The outcome in `formula` must be a single numeric
                        variable.",
                 "i" = "Got {.cls {class(y)}}."))
    }
    as.numeric(y)
  })

  # 2. Design matrices with the brain fixed at 0, 1 and 2 ---------------------
  # NOTE: the model frame is built on the full data and subset afterwards (as
  # in `precompile_lm()`), so factor levels match `unpack_formula()`
  X_at <- function(d, value) {
    d[[brain_var]] <- rep(value, nrow(d))
    mf <- stats::model.frame(rhs_terms, data = d, na.action = stats::na.pass)
    stats::model.matrix(rhs_terms, data = mf[keep, , drop = FALSE])
  }

  not_linear <- function() {
    vw_error(c("x" = "The brain measure {.val {brain_var}} must enter `formula`
                      linearly.",
               "i" = "Main effects and interactions (e.g.
                      {.code {brain_var} * sex}) are supported; transformations
                      such as {.code log()}, {.code poly()}, {.code I(x^2)} or
                      {.code scale()} are not.",
               ">" = "Transform the brain data before the analysis instead."),
             call = NULL)
  }

  # A transformation can also fail outright on a constant placeholder (e.g.
  # `poly()` needs several unique values)
  X_list <- tryCatch(
    lapply(c(0, 1, 2), function(value) lapply(data_list, X_at, value = value)),
    error = function(e) not_linear())

  X0 <- X_list[[1]]
  X1 <- X_list[[2]]
  X2 <- X_list[[3]]

  term_names <- colnames(X0[[1]])
  n_terms <- length(term_names)

  if (!all(vapply(X0, function(x) identical(colnames(x), term_names), logical(1)))) {
    vw_error(c("x" = "The design matrix is not the same across imputations.",
               "i" = "This usually means a factor has different levels in
                      different imputed datasets."))
  }

  D_full <- Map(`-`, X1, X0)

  # The brain enters linearly only if the columns at brain = 2 are exactly
  # twice those at brain = 1 (relative to brain = 0)
  is_linear <- vapply(seq_len(m), function(i) {
    dev <- X2[[i]] - X0[[i]] - 2 * D_full[[i]]
    all(is.finite(dev)) && max(abs(dev)) <= 1e-8 * max(1, abs(D_full[[i]]))
  }, logical(1))

  if (!all(is_linear)) not_linear()

  is_brain <- Reduce(`|`, lapply(D_full, function(d) colSums(abs(d)) > 0))

  if (!any(is_brain)) {
    vw_error("The brain measure {.val {brain_var}} does not enter the design
              matrix of `formula`.")
  }

  brain_cols <- which(is_brain)
  z_cols <- which(!is_brain)

  q <- length(brain_cols)
  p_z <- length(z_cols)

  df <- n_obs - n_terms

  if (df <= 0L) {
    vw_error(c("x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."))
  }

  Z <- lapply(X0, function(x) x[, z_cols, drop = FALSE])
  D <- lapply(D_full, function(d) d[, brain_cols, drop = FALSE])

  has_intercept <- attr(rhs_terms, "intercept") == 1L

  # 3. Covariate projections and the residualised outcome ----------------------
  H <- ZtZ_inv <- ytil <- gy <- vector("list", m)
  yWy <- tss <- numeric(m)

  for (i in seq_len(m)) {

    Zi <- Z[[i]]
    wi <- w_list[[i]]
    yi <- y_list[[i]]

    if (p_z > 0L) {

      Zw <- if (is.null(wi)) Zi else Zi * sqrt(wi)

      rank_i <- qr(Zw)$rank
      if (rank_i < p_z) {
        vw_error(c("x" = "The design matrix is rank deficient
                          (rank {.val {rank_i}} < {.val {p_z}} covariate terms).",
                   ">" = "Check for collinear or constant predictors in your
                          model: {.or {.val {term_names[z_cols]}}}."))
      }

      ZtZ_inv[[i]] <- chol2inv(chol(crossprod(Zw)))

      # H_Z = (Z'WZ)^-1 Z'W  (p_z x n_obs)
      Hi <- tcrossprod(ZtZ_inv[[i]], Zi)
      if (!is.null(wi)) Hi <- Hi * rep(wi, each = p_z)

    } else {
      # No covariates at all (e.g. `y ~ 0 + vw_thickness`)
      ZtZ_inv[[i]] <- matrix(0, 0L, 0L)
      Hi <- matrix(0, 0L, n_obs)
    }

    H[[i]] <- Hi

    gy[[i]] <- drop(Hi %*% yi)
    ytil[[i]] <- yi - drop(Zi %*% gy[[i]])

    wv <- if (is.null(wi)) 1 else wi
    yWy[i] <- sum(wv * ytil[[i]]^2)

    # Total sum of squares of the outcome (the same at every vertex)
    tss[i] <- if (has_intercept) {
      sw <- if (is.null(wi)) n_obs else sum(wi)
      sum(wv * yi^2) - sw * (sum(wv * yi) / sw)^2
    } else {
      sum(wv * yi^2)
    }
  }

  structure(
    list(Z = Z,
         H = H,
         ZtZ_inv = ZtZ_inv,
         dZ = lapply(ZtZ_inv, diag),
         D = D,
         ytil = ytil,
         gy = gy,
         yWy = yWy,
         tss = tss,
         w = w_list,
         sw = lapply(w_list, function(w) if (is.null(w)) n_obs else sum(w)),
         slogw = lapply(w_list, function(w) if (is.null(w)) 0 else sum(log(w))),
         keep = keep,
         n_obs = n_obs,
         n_terms = n_terms,
         q = q,
         df = df,
         terms = term_names,
         brain_var = brain_var,
         brain_cols = brain_cols,
         z_cols = z_cols,
         has_intercept = has_intercept,
         m = m),
    class = c("vw_lm_bx_template", "vw_lm_template"))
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

  # Brain as exposure: the design changes from vertex to vertex.
  # NOTE: a plain branch rather than S3 dispatch, so that the parallel workers
  # only need the functions passed to `foreach(.export = )`
  if (inherits(template, "vw_lm_bx_template")) {
    return(chunk_lm_bx(Y, template = template, cov_eff = cov_eff,
                       pvalue_method = pvalue_method, min_pvalue = min_pvalue))
  }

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

  if (!is.null(cov_eff)) out$cov <- .pool_cov(cov_w, qhat, cov_eff = cov_eff, m = m)

  out
}


#' @title Pool the covariance between two terms across imputed datasets
#'
#' @param cov_w List of `m` within-imputation covariance vectors (one value
#'   per vertex).
#' @param qhat List of `m` coefficient matrices (`n_terms` x `n_vertices`).
#' @param cov_eff Integer vector of length two: the two term indices.
#' @param m Number of (imputed) datasets.
#'
#' @returns A 1 x `n_vertices` matrix.
#'
#' @keywords internal
#' @noRd
.pool_cov <- function(cov_w, qhat, cov_eff, m = length(cov_w)) {

  if (m == 1) return(matrix(cov_w[[1]], nrow = 1L))

  # Within-imputation covariance
  ubar_cov <- Reduce(`+`, cov_w) / m
  # Between-imputation covariance
  e1 <- do.call(rbind, lapply(qhat, function(q) q[cov_eff[1], ]))
  e2 <- do.call(rbind, lapply(qhat, function(q) q[cov_eff[2], ]))
  e1 <- e1 - rep(colMeans(e1), each = m)
  e2 <- e2 - rep(colMeans(e2), each = m)
  b_cov <- colSums(e1 * e2) / (m - 1)

  matrix(ubar_cov + (1 + 1 / m) * b_cov, nrow = 1L)
}


#' @title Fit linear models with the brain as exposure, for a chunk of vertices
#'
#' @description
#' The brain-as-exposure counterpart of [chunk_lm()] (which dispatches here for
#' templates built by [precompile_lm()] from a formula such as
#' `bmi ~ vw_thickness + age`). At each vertex the design is \eqn{[Z, B_v]},
#' where \eqn{B_v} holds the `q` brain-dependent columns. By Frisch-Waugh-Lovell:
#'
#' \deqn{\tilde{B} = B - Z H_Z B, \quad S = \tilde{B}'W\tilde{B}, \quad
#'   \hat{\beta}_B = S^{-1}\tilde{B}'W\tilde{y}}
#' \deqn{\hat{\gamma} = H_Z y - (H_Z B)\hat{\beta}_B, \quad
#'   RSS = \tilde{y}'W\tilde{y} - \hat{\beta}_B'\tilde{B}'W\tilde{y}}
#'
#' and the coefficient (co)variances follow from the block inverse of
#' \eqn{X'WX}: \eqn{\sigma^2 S^{-1}} for the brain terms and
#' \eqn{\sigma^2 [(Z'WZ)^{-1} + (H_Z B) S^{-1} (H_Z B)']} for the others. All
#' of these are vectorised over the vertices of the chunk, so results are
#' exactly those of `stats::lm()` at each vertex.
#'
#' Vertices where a brain column is (nearly) constant, or (nearly) collinear
#' with the covariates or with the other brain columns, cannot be estimated:
#' they are flagged in the `ok` element and dropped from all other outputs.
#'
#' @inheritParams chunk_lm
#' @param template A `vw_lm_bx_template`, see [precompile_lm()].
#' @param tol Numerical tolerance for the degenerate vertex checks above.
#'
#' @returns As [chunk_lm()], restricted to the vertices that could be
#'   estimated, plus a logical vector `ok` (one element per column of `Y`). Note
#'   that `resid` holds the residualised **exposure** (the first brain column,
#'   adjusted for the covariates), not the residuals of the outcome: it is the
#'   former that determines the spatial smoothness of the statistic maps, and
#'   is what the cluster-wise corrections need.
#'
#' @seealso [chunk_lm()], [precompile_lm()], [run_vw_lm()].
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
chunk_lm_bx <- function(Y,
                        template,
                        cov_eff = NULL,
                        pvalue_method = "t",
                        min_pvalue = 2^-149,
                        tol = 1e-8) {

  m <- template$m
  n <- template$n_obs
  P <- template$n_terms
  q <- template$q
  df <- template$df
  bc <- template$brain_cols
  zc <- template$z_cols
  p_z <- length(zc)
  k <- ncol(Y)

  qhat <- se <- mfit <- vector("list", m)
  cov_w <- if (is.null(cov_eff)) NULL else vector("list", m)

  bres_sum <- NULL
  ok <- rep(TRUE, k)

  for (i in seq_len(m)) {

    wi <- template$w[[i]]
    wv <- if (is.null(wi)) 1 else wi

    Z <- template$Z[[i]]
    H <- template$H[[i]]
    D <- template$D[[i]]
    ytil <- template$ytil[[i]]

    # Brain-dependent columns, residualised on the covariates ---------------
    PB <- Bt <- vector("list", q) # H_Z B_j and B_j - Z H_Z B_j
    raw <- vector("list", q)      # B_j'WB_j, to judge collinearity

    for (j in seq_len(q)) {
      Bj <- Y * D[, j]
      PB[[j]] <- H %*% Bj
      Bt[[j]] <- Bj - Z %*% PB[[j]]
      raw[[j]] <- colSums(wv * Bj * Bj)
    }

    WBt <- lapply(Bt, function(b) wv * b)

    S <- matrix(list(), q, q)
    for (j in seq_len(q)) {
      for (l in j:q) S[[j, l]] <- S[[l, j]] <- colSums(WBt[[j]] * Bt[[l]])
    }

    # A brain column that is (nearly) constant or explained by the covariates
    bad <- Reduce(`|`, lapply(seq_len(q), function(j) !(S[[j, j]] > tol * raw[[j]])))
    for (j in seq_len(q)) S[[j, j]][bad] <- NA_real_

    Sinv <- .batched_sym_inv(S)

    # ... or (nearly) collinear with the other brain columns: huge variance
    # inflation (VIF_j = S_jj * [S^-1]_jj, which is 1 for orthogonal columns)
    for (j in seq_len(q)) {
      vif <- S[[j, j]] * Sinv[[j, j]]
      bad <- bad | !(is.finite(vif) & vif < 1 / tol)
    }

    # Coefficients -----------------------------------------------------------
    cvec <- lapply(WBt, function(b) colSums(b * ytil))

    beta <- lapply(seq_len(q), function(j) {
      Reduce(`+`, lapply(seq_len(q), function(l) Sinv[[j, l]] * cvec[[l]]))
    })

    rss <- template$yWy[i] - Reduce(`+`, Map(`*`, cvec, beta))
    # A (tiny) negative value is round-off on a perfect fit
    bad <- bad | !(is.finite(rss) & rss > 0)
    rss[bad] <- NA_real_

    ok <- ok & is.finite(rss)

    sigma2 <- rss / df

    b <- matrix(NA_real_, P, k)
    v <- matrix(NA_real_, P, k) # unscaled variances: diag((X'WX)^-1)

    for (j in seq_len(q)) {
      b[bc[j], ] <- beta[[j]]
      v[bc[j], ] <- Sinv[[j, j]]
    }

    if (p_z > 0L) {
      g <- matrix(template$gy[[i]], p_z, k)
      vz <- matrix(template$dZ[[i]], p_z, k)

      for (j in seq_len(q)) {
        g <- g - PB[[j]] * rep(beta[[j]], each = p_z)
        for (l in seq_len(q)) {
          vz <- vz + PB[[j]] * PB[[l]] * rep(Sinv[[j, l]], each = p_z)
        }
      }

      b[zc, ] <- g
      v[zc, ] <- vz
    }

    qhat[[i]] <- b
    se[[i]] <- sqrt(v * rep(sigma2, each = P))

    # Model fit statistics (same definitions as `chunk_lm()`) ----------------
    r2 <- 1 - rss / template$tss[i]
    r2_adj <- 1 - (1 - r2) * (n - as.integer(template$has_intercept)) / df
    log_lik <- 0.5 * (template$slogw[[i]] -
                        n * (log(2 * pi) + 1 - log(n) + log(rss)))
    aic <- -2 * log_lik + 2 * (P + 1)

    mfit[[i]] <- rbind(r2, r2_adj, sqrt(sigma2), aic, deparse.level = 0)

    # Residualised exposure, for the smoothness estimation -------------------
    bres_sum <- if (is.null(bres_sum)) Bt[[1]] else bres_sum + Bt[[1]]

    # Covariance between two terms --------------------------------------------
    if (!is.null(cov_eff)) {
      cov_w[[i]] <- .bx_vcov_entry(cov_eff[1], cov_eff[2], bc = bc, zc = zc,
                                   Sinv = Sinv, PB = PB,
                                   ZtZ_inv = template$ZtZ_inv[[i]]) * sigma2
    }
  }

  # Drop vertices that could not be estimated (in any imputed dataset) -------
  keep_cols <- function(x) x[, ok, drop = FALSE]

  qhat <- lapply(qhat, keep_cols)
  se <- lapply(se, keep_cols)

  pooled <- vw_pool_fast(qhat = qhat, se = se, m = m, df_com = df,
                         pvalue_method = pvalue_method,
                         min_pvalue = min_pvalue)

  out <- list(coef = pooled$coef,
              se = pooled$se,
              p = pooled$p,
              resid = keep_cols(if (m == 1) bres_sum else bres_sum / m),
              mfit = keep_cols(if (m == 1) mfit[[1]] else Reduce(`+`, mfit) / m),
              cov = NULL,
              ok = ok)

  if (!is.null(cov_eff)) {
    cov_w <- lapply(cov_w, function(x) x[ok])
    out$cov <- .pool_cov(cov_w, qhat, cov_eff = cov_eff, m = m)
  }

  out
}


#' @title Invert many small symmetric matrices at once
#'
#' @param S A `q` x `q` list-matrix whose elements are numeric vectors (one
#'   value per vertex), i.e. one `q` x `q` matrix per vertex.
#'
#' @returns The inverses, in the same format. Vertices whose matrix contains
#'   `NA` or is singular get `NA`.
#'
#' @keywords internal
#' @noRd
.batched_sym_inv <- function(S) {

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

  for (j in seq_len(q)) for (l in seq_len(q)) out[[j, l]] <- inv[, j, l]

  out
}


#' @title One entry of the (unscaled) coefficient covariance, brain as exposure
#'
#' @description
#' Element `[a, b]` of \eqn{(X'WX)^{-1}} at every vertex, from the block
#' inverse of the design split into covariates \eqn{Z} and brain columns
#' \eqn{B}:
#' \deqn{\begin{bmatrix} (Z'WZ)^{-1} + P S^{-1} P' & -P S^{-1} \\
#'   -S^{-1} P' & S^{-1} \end{bmatrix}, \quad P = H_Z B}
#'
#' @param a,b Term (design column) indices.
#' @param bc,zc Indices of the brain and covariate columns.
#' @param Sinv `q` x `q` list-matrix of per-vertex inverses.
#' @param PB List of `q` matrices \eqn{H_Z B_j} (`p_z` x `n_vertices`).
#' @param ZtZ_inv \eqn{(Z'WZ)^{-1}}.
#'
#' @returns A numeric vector, one value per vertex.
#'
#' @keywords internal
#' @noRd
.bx_vcov_entry <- function(a, b, bc, zc, Sinv, PB, ZtZ_inv) {

  q <- length(bc)

  ja <- match(a, bc)
  jb <- match(b, bc)

  # Both brain terms
  if (!is.na(ja) && !is.na(jb)) return(Sinv[[ja, jb]])

  # One brain term: let `b` be the brain one
  if (!is.na(ja)) {
    jb <- ja
    a <- b
  }

  ra <- match(a, zc)

  if (!is.na(jb)) {
    return(-Reduce(`+`, lapply(seq_len(q), function(l) {
      PB[[l]][ra, ] * Sinv[[l, jb]]
    })))
  }

  # Both covariate terms
  rb <- match(b, zc)

  out <- ZtZ_inv[ra, rb]
  for (j in seq_len(q)) {
    for (l in seq_len(q)) {
      out <- out + PB[[j]][ra, ] * PB[[l]][rb, ] * Sinv[[j, l]]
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
