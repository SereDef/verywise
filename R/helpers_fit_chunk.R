# =============================================================================
# Chunk fitters: fit a model at every vertex of a chunk of the super-subject
# matrix and return its (pooled) statistics. Per-vertex lme4 fits
# (run_vw_lmm(), run_vw_slowlmm(), run_voxw_lmm()); closed-form OLS/WLS over
# the whole chunk (run_vw_lm(), brain as outcome or predictor); closed-form
# random-intercept LMM (run_vw_fastlmm(), run_vw_fed_aggr(); see
# helpers_lambda_search.R for the algebra).
#
# Internal:
#   fit_chunk_lmer()
#   fit_chunk_closed_form()
#   fit_chunk_lm()
#   fit_chunk_lm.vw_lm_outcome()
#   fit_chunk_lm.vw_lm_predictor()
#   compute_lm_fit_stats()
#   finish_chunk()
#   compute_vcov_entry_predictor()
#   fit_chunk_fastlmm()
#   finish_fastlmm()
#   fit_chunk_fed()
# Constants:
#   LM_FIT_STATS
#   LM_FIT_LABELS
#   FASTLMM_FIT_STATS
#   FASTLMM_FIT_LABELS
# =============================================================================

# Names of the model fit statistics stored by `run_vw_lm`: these are the rows
# of the `mfit` output matrix (in this order) and they are also used as the
# suffix of the corresponding .mgh files.
LM_FIT_STATS <- c("r2", "r2adj", "sigma", "aic")


# Pretty labels for LM_FIT_STATS (used in the printed / yaml summary)
LM_FIT_LABELS <- c(
  r2 = "R\u00b2",
  r2adj = "Adjusted R\u00b2",
  sigma = "Residual SD",
  aic = "AIC"
)


# Rows of the `mfit` output matrix (in this order). These are also the suffixes
# of the corresponding .mgh files.
FASTLMM_FIT_STATS <- c("lambda", "icc", "sigma2", "tau2", "aic")


# Pretty labels for the printed / yaml summary
FASTLMM_FIT_LABELS <- c(
  lambda = "Variance ratio \u03bb",
  icc = "ICC",
  sigma2 = "Residual variance \u03c3\u00b2",
  tau2 = "Random intercept variance \u03c4\u00b2",
  aic = "AIC"
)


#' @title Fit one chunk of vertices, one model at a time
#'
#' @description
#' The inner loop shared by the "one model per vertex" pipelines
#' ([run_vw_lmm()], [run_vw_slowlmm()] and [run_voxw_lmm()]): for every vertex in
#' `chunk` it extracts the brain data, fits the model(s) through `fit_fun`,
#' pools the results across imputed datasets with `pool_vertex()`, logs any errors
#' or warnings and writes the statistics into their file-backed containers.
#'
#' Vertices whose model failed are logged and skipped, so they keep the initial
#' values of the output containers (`NA` for estimates, 1 for p-values).
#'
#' @param chunk Integer vector of vertex indices, an element of `chunk_seq`.
#' @param chunk_seq The full list of chunks, see `make_chunk_sequence()`.
#' @param brain_data An [bigstatsr::FBM] with one column per vertex.
#' @param fit_fun A function of a single argument (the vertex data) returning a
#'   list of per-dataset model outputs, i.e. the `out_stats` input of
#'   `pool_vertex()`.
#' @param fbms The output containers, see `build_output_fbms()`.
#' @param m Number of (imputed) datasets.
#' @param n_terms Number of (fixed effect) model terms.
#' @param cov_eff Optional pair of term indices whose covariance is extracted.
#' @param log_file Path of the file collecting model fitting issues.
#' @param progress_file Path of the file collecting progress updates.
#' @param verbose Logical.
#'
#' @returns `NULL`, invisibly. Called for its side effects on `fbms`.
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
fit_chunk_lmer <- function(
  chunk,
  chunk_seq,
  brain_data,
  fit_fun,
  fbms,
  m,
  n_terms,
  cov_eff = NULL,
  log_file,
  progress_file,
  verbose = TRUE
) {
  # Progress updates
  progress_tracker <- init_progress_tracker(
    chunk,
    chunk_seq,
    progress_file = progress_file,
    verbose = verbose
  )

  for (v in chunk) {
    update_progress_tracker(
      v,
      progress_tracker,
      progress_file = progress_file,
      verbose = verbose
    )

    # NOTE: brain_data does not need to be copied to each worker with doParallel
    # Loop through imputed datasets and run analyses
    out_stats <- fit_fun(brain_data[, v])

    # Pool results
    pooled_stats <- pool_vertex(
      out_stats,
      m = m,
      n_terms = n_terms,
      cov_eff = cov_eff
    )

    # Log errors (if any)
    if (is.character(pooled_stats)) {
      cat(paste0(v, "\t", pooled_stats, "\n"), file = log_file, append = TRUE)
      # & skip to the next value of v
      next
    }

    # Log warnings (if any)
    if (pooled_stats$warning != "") {
      cat(
        paste0(v, "\t", pooled_stats$warning, "\n"),
        file = log_file,
        append = TRUE
      )
    }

    write_chunk_results(fbms, v, pooled_stats)
  }

  invisible(NULL)
}


#' @title Fit one chunk of vertices with a closed-form model
#'
#' @description
#' The inner loop shared by the closed-form pipelines ([run_vw_lm()] and
#' [run_vw_fastlmm()]): reads the brain data of a chunk, skips (and logs)
#' vertices with non-finite values, fits all the others at once through
#' `fit_fun` and writes the statistics into their file-backed containers.
#'
#' Skipped vertices keep the initial values of the output containers (`NA` for
#' estimates, 1 for p-values).
#'
#' @param chunk Integer vector of vertex indices.
#' @param chunk_seq List of all chunks, for progress reporting.
#' @param ss The super-subject FBM.
#' @param keep_rows Rows of `ss` used by the model, see the model template.
#' @param fit_fun Function of the `n_obs` x `n_vertices` brain data matrix
#'   returning the chunk statistics, e.g. a call to `fit_chunk_lm()`. A logical
#'   `ok` element, when present, flags the vertices that could be estimated.
#' @param out Output FBMs, see `build_output_fbms()`.
#' @param log_file,progress_file Paths of the issues and progress logs.
#' @param verbose Logical.
#'
#' @returns `NULL`, invisibly; results are written into `out`.
#'
#' @noRd
fit_chunk_closed_form <- function(
  chunk,
  chunk_seq,
  ss,
  keep_rows,
  fit_fun,
  out,
  log_file,
  progress_file,
  verbose = TRUE
) {
  init_progress_tracker(
    chunk,
    chunk_seq,
    progress_file = progress_file,
    verbose = verbose
  )

  # One column per vertex, one row per (used) observation
  Y <- ss[keep_rows, chunk, drop = FALSE]

  # Skip (and log) vertices with non-finite brain data
  is_ok <- is.finite(colSums(Y))

  if (!all(is_ok)) {
    cat(
      paste0(
        chunk[!is_ok],
        "\t",
        "Non-finite values in the brain data, vertex skipped.\n",
        collapse = ""
      ),
      file = log_file,
      append = TRUE
    )
    chunk <- chunk[is_ok]
    Y <- Y[, is_ok, drop = FALSE]
  }

  if (!length(chunk)) {
    return(invisible(NULL))
  }

  stats <- fit_fun(Y)

  # With the brain as predictor, some vertices cannot be estimated (e.g. the
  # brain measure is constant, or collinear with the covariates)
  if (!is.null(stats$ok) && !all(stats$ok)) {
    cat(
      paste0(
        chunk[!stats$ok],
        "\t",
        "Brain exposure constant or collinear with the covariates,",
        " vertex skipped.\n",
        collapse = ""
      ),
      file = log_file,
      append = TRUE
    )
    chunk <- chunk[stats$ok]
  }

  write_chunk_results(out, chunk, stats)
}


#' @title Fit linear models for a whole chunk of vertices at once
#'
#' @description
#' Solves the (weighted) least squares problem for many vertices
#' simultaneously, using the quantities pre-computed by `precompile_lm()`, and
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
#' @param template A `vw_lm_template` object (`vw_lm_outcome` or `vw_lm_predictor`), see `precompile_lm()`.
#' @param cov_eff Optional integer vector of length two giving the indices of
#'   the two fixed-effect terms whose covariance should be extracted (used in
#'   simple slope analyses).
#' @param pvalue_method Either `"t"` (p-values from the t-distribution, using
#'   the exact residual degrees of freedom and, with multiple imputation, the
#'   Barnard-Rubin adjustment) or `"t-as-z"` (normal approximation, as once used in
#'   [run_vw_lmm()]).
#' @param min_pvalue Numeric lower bound for p-values, to avoid
#'   \eqn{-\log_{10}(0) = \infty}. Default: `2^-149`.
#' @param ... Passed on to the methods.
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
#' @seealso `precompile_lm()`, `pool_chunk()`, [run_vw_lm()].
#'
#' @author Serena Defina, 2026.
#' @noRd
fit_chunk_lm <- function(
  Y,
  template,
  cov_eff = NULL,
  pvalue_method = "t",
  min_pvalue = 2^-149,
  ...
) {
  UseMethod("fit_chunk_lm", template)
}


#' @export
#' @noRd
fit_chunk_lm.vw_lm_outcome <- function(
  Y,
  template,
  cov_eff = NULL,
  pvalue_method = "t",
  min_pvalue = 2^-149,
  ...
) {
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
    rob <- template$robust

    if (is.null(rob)) {
      # SE = sqrt( diag((X'WX)^-1) * sigma^2 ): outer product over the chunk
      se[[i]] <- sqrt(tcrossprod(template$dXtX[[i]], sigma2))
    } else {
      # Sandwich: b - beta = H e, so Var(b_j) = sum_i (H_ji e_i)^2 (summed
      # within clusters first, when given)
      Hi <- template$H[[i]]
      se[[i]] <- t(vapply(
        seq_len(p),
        function(j) sqrt(compute_robust_var(Hi[j, ] * r, rob)),
        numeric(k)
      ))
      if (k == 1L) se[[i]] <- matrix(se[[i]], p, 1L)
    }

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

    mfit[[i]] <- compute_lm_fit_stats(
      rss,
      tss = tss,
      n = n,
      df = df,
      n_terms = p,
      slogw = template$slogw[[i]],
      has_intercept = template$has_intercept
    )

    # Covariance between two terms ---------------------------------------
    if (!is.null(cov_eff)) {
      cov_w[[i]] <- if (is.null(rob)) {
        template$XtX_inv[[i]][cov_eff[1], cov_eff[2]] * sigma2
      } else {
        compute_robust_var(
          template$H[[i]][cov_eff[1], ] * r,
          rob,
          scores_b = template$H[[i]][cov_eff[2], ] * r
        )
      }
    }
  }

  finish_chunk(
    qhat,
    se = se,
    resid_sum = resid_sum,
    mfit = mfit,
    df = template$df_test %||% df,
    pvalue_method = pvalue_method,
    min_pvalue = min_pvalue,
    cov_eff = cov_eff,
    cov_w = cov_w
  )
}


#' @title Fit linear models with the brain as exposure, for a chunk of vertices
#'
#' @description
#' The brain-as-exposure counterpart of `fit_chunk_lm()` (which dispatches here for
#' templates built by `precompile_lm()` from a formula such as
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
#' @inheritParams fit_chunk_lm
#' @param template A `vw_lm_predictor` template, see `precompile_lm()`.
#' @param ... Unused.
#' @param tol Numerical tolerance for the degenerate vertex checks above.
#'
#' @returns As `fit_chunk_lm()`, restricted to the vertices that could be
#'   estimated, plus a logical vector `ok` (one element per column of `Y`). Note
#'   that `resid` holds the residualised **exposure** (the first brain column,
#'   adjusted for the covariates), not the residuals of the outcome: it is the
#'   former that determines the spatial smoothness of the statistic maps, and
#'   is what the cluster-wise corrections need.
#'
#' @seealso `fit_chunk_lm()`, `precompile_lm()`, [run_vw_lm()].
#'
#' @author Serena Defina, 2026.
#'
#' @export
#' @noRd
fit_chunk_lm.vw_lm_predictor <- function(
  Y,
  template,
  cov_eff = NULL,
  pvalue_method = "t",
  min_pvalue = 2^-149,
  tol = 1e-8,
  ...
) {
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
    raw <- vector("list", q) # B_j'WB_j, to judge collinearity

    for (j in seq_len(q)) {
      Bj <- Y * D[, j]
      PB[[j]] <- H %*% Bj
      Bt[[j]] <- Bj - Z %*% PB[[j]]
      raw[[j]] <- colSums(wv * Bj * Bj)
    }

    WBt <- lapply(Bt, function(b) wv * b)

    S <- matrix(list(), q, q)
    for (j in seq_len(q)) {
      for (l in j:q) {
        S[[j, l]] <- S[[l, j]] <- colSums(WBt[[j]] * Bt[[l]])
      }
    }

    # A brain column that is (nearly) constant or explained by the covariates
    bad <- Reduce(
      `|`,
      lapply(seq_len(q), function(j) !(S[[j, j]] > tol * raw[[j]]))
    )
    for (j in seq_len(q)) {
      S[[j, j]][bad] <- NA_real_
    }

    Sinv <- invert_sym_batched(S)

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
    rob <- template$robust

    if (is.null(rob)) {
      se[[i]] <- sqrt(v * rep(sigma2, each = P))
    } else {
      # Sandwich: every coefficient is linear in the outcome errors. For the
      # brain terms b_B - beta_B = S^-1 Bt'W e, and for the covariates
      # g - gamma = H_Z e - (H_Z B)(b_B - beta_B), so their per-observation
      # scores follow from those of the brain terms
      e <- ytil
      for (j in seq_len(q)) {
        e <- e - Bt[[j]] * rep(beta[[j]], each = n)
      }
      # Scores are summed within clusters first: that is linear, so the
      # covariate scores can be assembled from the cluster sums
      score_b <- lapply(seq_len(q), function(j) {
        h <- Reduce(
          `+`,
          lapply(seq_len(q), function(l) WBt[[l]] * rep(Sinv[[j, l]], each = n))
        )
        aggregate_scores(h * e, rob)
      })
      n_rows <- nrow(score_b[[1]])
      score_of <- function(col) {
        jb <- match(col, bc)
        if (!is.na(jb)) {
          return(score_b[[jb]])
        }
        a <- match(col, zc)
        sc <- aggregate_scores(H[a, ] * e, rob)
        for (j in seq_len(q)) {
          sc <- sc - rep(PB[[j]][a, ], each = n_rows) * score_b[[j]]
        }
        sc
      }
      # Variances: the brain terms directly; for the covariates the square of
      # (H_Z e - sum_j PB_j s_j) is expanded, so that without clusters the
      # first two parts are matrix products and no n x k score is built per
      # covariate
      cs <- matrix(list(), q, q)
      for (j in seq_len(q)) {
        for (l in j:q) {
          cs[[j, l]] <- cs[[l, j]] <- colSums(score_b[[j]] * score_b[[l]])
        }
      }
      vr <- matrix(NA_real_, P, k)
      for (j in seq_len(q)) {
        vr[bc[j], ] <- cs[[j, j]]
      }
      if (p_z > 0L) {
        if (is.null(rob$cluster)) {
          vz <- (H * H) %*% (e * e)
          cross <- lapply(score_b, function(sb) H %*% (e * sb))
        } else {
          vz <- matrix(NA_real_, p_z, k)
          cross <- rep(list(matrix(NA_real_, p_z, k)), q)
          for (a in seq_len(p_z)) {
            A <- aggregate_scores(H[a, ] * e, rob)
            vz[a, ] <- colSums(A * A)
            for (j in seq_len(q)) {
              cross[[j]][a, ] <- colSums(A * score_b[[j]])
            }
          }
        }
        for (j in seq_len(q)) {
          vz <- vz - 2 * PB[[j]] * cross[[j]]
          for (l in seq_len(q)) {
            vz <- vz + PB[[j]] * PB[[l]] * rep(cs[[j, l]], each = p_z)
          }
        }
        vr[zc, ] <- vz
      }
      se[[i]] <- sqrt(pmax(vr, 0) * rob$adj)
      se[[i]][, !ok] <- NA_real_
    }

    # Model fit statistics (same definitions as with the brain as outcome) ---
    mfit[[i]] <- compute_lm_fit_stats(
      rss,
      tss = template$tss[i],
      n = n,
      df = df,
      n_terms = P,
      slogw = template$slogw[[i]],
      has_intercept = template$has_intercept
    )

    # Residualised exposure, for the smoothness estimation -------------------
    bres_sum <- if (is.null(bres_sum)) Bt[[1]] else bres_sum + Bt[[1]]

    # Covariance between two terms --------------------------------------------
    if (!is.null(cov_eff)) {
      cov_w[[i]] <- if (is.null(rob)) {
        compute_vcov_entry_predictor(
          cov_eff[1],
          cov_eff[2],
          bc = bc,
          zc = zc,
          Sinv = Sinv,
          PB = PB,
          ZtZ_inv = template$ZtZ_inv[[i]]
        ) *
          sigma2
      } else {
        compute_robust_var(
          score_of(cov_eff[1]),
          rob,
          scores_b = score_of(cov_eff[2]),
          aggregated = TRUE
        )
      }
    }
  }

  # Vertices that could not be estimated (in any imputed dataset) are dropped
  finish_chunk(
    qhat,
    se = se,
    resid_sum = bres_sum,
    mfit = mfit,
    df = template$df_test %||% df,
    pvalue_method = pvalue_method,
    min_pvalue = min_pvalue,
    cov_eff = cov_eff,
    cov_w = cov_w,
    ok = ok
  )
}


#' Model fit statistics of a single-level linear model
#'
#' @param rss Residual sums of squares, one per vertex.
#' @param tss Total sums of squares (one per vertex, or a single value).
#' @param n,df,n_terms Number of observations, residual degrees of freedom
#'   and number of terms.
#' @param slogw Sum of the log weights (0 when unweighted), for the AIC.
#' @param has_intercept Logical; whether the adjusted \eqn{R^2} loses a degree
#'   of freedom to the intercept.
#'
#' @returns A 4 x `n_vertices` matrix with the rows of `LM_FIT_STATS`:
#'   \eqn{R^2}, adjusted \eqn{R^2}, residual standard deviation and AIC (as
#'   `stats::AIC()` on an `lm` object).
#'
#' @noRd
compute_lm_fit_stats <- function(
  rss,
  tss,
  n,
  df,
  n_terms,
  slogw,
  has_intercept
) {
  r2 <- 1 - rss / tss
  r2_adj <- 1 - (1 - r2) * (n - as.integer(has_intercept)) / df
  log_lik <- 0.5 * (slogw - n * (log(2 * pi) + 1 - log(n) + log(rss)))
  aic <- -2 * log_lik + 2 * (n_terms + 1)

  rbind(r2, r2_adj, sqrt(rss / df), aic, deparse.level = 0)
}


#' Pool the statistics of a chunk across imputed datasets
#'
#' Shared by the closed-form chunk fitters: pools the coefficients with
#' Rubin's rules (see `pool_chunk()`) and averages the residuals and the fit
#' statistics across the `m` imputed datasets.
#'
#' @param qhat,se Lists of `m` coefficient and standard error matrices.
#' @param resid_sum Sum of the `m` residual matrices.
#' @param mfit List of `m` fit statistic matrices.
#' @param df Residual degrees of freedom of the complete-data model.
#' @param cov_eff,cov_w Indices of two terms and the list of `m` within
#'   imputation covariances between them, or `NULL`.
#' @param ok Optional logical vector: only these vertices (columns) are kept.
#' @inheritParams fit_chunk_lm
#'
#' @returns A `list` with `coef`, `se`, `p`, `resid`, `mfit`, `cov` (or
#'   `NULL`) and, when given, `ok`.
#'
#' @noRd
finish_chunk <- function(
  qhat,
  se,
  resid_sum,
  mfit,
  df,
  pvalue_method = "t",
  min_pvalue = 2^-149,
  cov_eff = NULL,
  cov_w = NULL,
  ok = NULL
) {
  m <- length(qhat)

  if (!is.null(ok)) {
    keep_cols <- function(x) x[, ok, drop = FALSE]
    qhat <- lapply(qhat, keep_cols)
    se <- lapply(se, keep_cols)
    resid_sum <- keep_cols(resid_sum)
    mfit <- lapply(mfit, keep_cols)
  }

  pooled <- pool_chunk(
    qhat = qhat,
    se = se,
    m = m,
    df_com = df,
    pvalue_method = pvalue_method,
    min_pvalue = min_pvalue
  )

  out <- list(
    coef = pooled$coef,
    se = pooled$se,
    p = pooled$p,
    # Average residuals and fit statistics across imputed datasets
    resid = if (m == 1) resid_sum else resid_sum / m,
    mfit = if (m == 1) mfit[[1]] else Reduce(`+`, mfit) / m,
    cov = NULL
  )

  if (!is.null(cov_eff)) {
    if (!is.null(ok)) {
      cov_w <- lapply(cov_w, \(x) x[ok])
    }
    out$cov <- pool_cov(cov_w, qhat, cov_eff = cov_eff, m = m)
  }

  if (!is.null(ok)) {
    out$ok <- ok
  }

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
#' @noRd
compute_vcov_entry_predictor <- function(a, b, bc, zc, Sinv, PB, ZtZ_inv) {
  q <- length(bc)

  ja <- match(a, bc)
  jb <- match(b, bc)

  # Both brain terms
  if (!is.na(ja) && !is.na(jb)) {
    return(Sinv[[ja, jb]])
  }

  # One brain term: let `b` be the brain one
  if (!is.na(ja)) {
    jb <- ja
    a <- b
  }

  ra <- match(a, zc)

  if (!is.na(jb)) {
    return(
      -Reduce(
        `+`,
        lapply(seq_len(q), function(l) {
          PB[[l]][ra, ] * Sinv[[l, jb]]
        })
      )
    )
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


#' @title Fit the fast LMM for a whole chunk of vertices
#'
#' @description
#' Solves the single-random-intercept model for many vertices at once, using the
#' quantities pre-computed by `precompile_fastlmm()`, and pools the results
#' across imputed datasets with Rubin's rules.
#'
#' @param Y Numeric matrix of brain data: one **row per observation** (already
#'   restricted and ordered to `template$keep`) and one **column per vertex**.
#' @param template A `vw_fastlmm_template`, see `precompile_fastlmm()`.
#' @param pvalue_method Either `"t"` (default, using the residual degrees of
#'   freedom) or `"t-as-z"` (normal approximation).
#' @param min_pvalue Numeric lower bound for p-values, to avoid
#'   \eqn{-\log_{10}(0) = \infty}. Default: `2^-149`.
#'
#' @details
#' For every candidate \eqn{\lambda} on the coarse grid the chunk is solved in
#' closed form (see `helpers_lambda_search.R`) and the profile (RE)ML
#' log-likelihood is evaluated. The maximising \eqn{\lambda} is selected
#' **per vertex** and then refined off the grid (see the `n_refine` and
#' `n_refine_rounds` settings of [lambda_search_control()]). Vertices that end up
#' sharing a \eqn{\lambda} are finished together, so each Cholesky factor is
#' reused rather than recomputed.
#'
#' Residuals are **marginal**, \eqn{y - X\hat\beta} (the random intercept is
#' not subtracted), because that is what the smoothness estimate (`mris_fwhm`)
#' should see for between-subject terms: their statistic is driven by the
#' subject-level deviations as well as by the residual noise. For
#' within-subject terms this overestimates the smoothness, i.e. it is
#' conservative.
#'
#' @returns A named `list` of matrices, each with one column per vertex:
#' \describe{
#'   \item{`coef`, `se`, `p`}{`n_terms` x `n_vertices` pooled estimates.}
#'   \item{`resid`}{`n_obs` x `n_vertices` marginal residuals,
#'     \eqn{Y - X\hat\beta}.}
#'   \item{`mfit`}{5 x `n_vertices` fit statistics, see `FASTLMM_FIT_STATS`.}
#' }
#'
#' @seealso `precompile_fastlmm()`, `pool_chunk()`, [run_vw_fastlmm()].
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
fit_chunk_fastlmm <- function(
  Y,
  template,
  pvalue_method = "t",
  min_pvalue = 2^-149
) {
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

  # Y'WY per vertex, shared by every lambda and every imputation
  w_obs <- template$w_obs
  YtY <- if (is.null(w_obs)) colSums(Y * Y) else colSums(w_obs * Y * Y)

  # Group sums of the outcome: S[k, v] = sum of Y[i, v] over i in group k
  S <- sum_rows_by_group(Y, group, K) # K x n_vert

  for (i in seq_len(m)) {
    fit <- template$fits[[i]]
    X <- fit$X
    G <- fit$G

    XtY <- crossprod(fit$Xw %||% X, Y) # X'WY, p x n_vert

    # Find the best variance ratio per vertex (grid, then refinement)
    best <- search_lambda(
      XtY = XtY,
      S = S,
      YtY = YtY,
      lambda_prof = fit$lambda_prof,
      XtX = fit$XtX,
      G = G,
      n_per_group = template$n_per_group,
      REML = template$REML,
      df = df,
      n_refine = template$n_refine,
      n_refine_rounds = template$n_refine_rounds,
      ridge = template$ridge,
      chol_tol = template$chol_tol,
      group_w = template$group_w
    )

    fin <- finish_fastlmm(
      best,
      XtX = fit$XtX,
      G = G,
      n_per_group = template$n_per_group,
      df = df,
      REML = template$REML,
      ridge = template$ridge,
      chol_tol = template$chol_tol,
      Y = Y,
      X = X,
      group_w = template$group_w,
      w_obs = w_obs,
      group = group
    )

    qhat[[i]] <- fin$coef
    se[[i]] <- fin$se
    mfit[[i]] <- fin$mfit
    resid_sum <- if (is.null(resid_sum)) fin$resid else resid_sum + fin$resid
  }

  out <- finish_chunk(
    qhat,
    se = se,
    resid_sum = resid_sum,
    mfit = mfit,
    df = template$df_test,
    pvalue_method = pvalue_method,
    min_pvalue = min_pvalue
  )
  out$cov <- NULL
  out
}


#' Finish a closed-form random-intercept fit at the chosen variance ratios
#'
#' Vertices that share a variance ratio \eqn{\lambda} are finished together,
#' so that each Cholesky factor is formed once. Shared by `fit_chunk_fastlmm()`
#' and `fit_chunk_fed()`.
#'
#' @param best The per-vertex solution of `search_lambda()`.
#' @param XtX,G,n_per_group,ridge,chol_tol See `compute_lambda_profile()`.
#' @param df,REML Residual degrees of freedom, and whether they are REML ones.
#' @param Y,X Optional brain data and design matrix: when given, the residuals
#'   are computed too.
#' @param group_w,w_obs,group Participant weights (one per group and one per
#'   observation) and the group index of every observation, for the weighted
#'   pseudo-likelihood. Its standard errors are then cluster-robust, which
#'   needs `Y` and `X`.
#'
#' @details
#' Without weights, \eqn{Var(\hat\beta) = \hat\sigma^2 A^{-1}}. With
#' participant weights \eqn{w_k} the model-based variance does not apply, and
#' the sandwich \eqn{A^{-1} (\sum_k U_k U_k') A^{-1} K/(K-1)} is used instead,
#' with the score of participant \eqn{k}
#' \eqn{U_k = w_k (X_k' e_k - c_k X_k' 1 \, 1' e_k)},
#' \eqn{c_k = \lambda / (1 + n_k \lambda)} and the marginal residuals
#' \eqn{e_k = y_k - X_k \hat\beta}. This is the estimator of `WeMix::mix()`
#' with level-2 weights. The AIC is not defined for a pseudo-likelihood and is
#' left `NA`.
#'
#' @returns A `list` with `n_terms` x `n_vertices` matrices `coef` and `se`,
#'   the `mfit` matrix (rows as `FASTLMM_FIT_STATS`) and the residuals `resid`
#'   (`NULL` without `Y`). Vertices without a solution are `NA`.
#'
#' @noRd
finish_fastlmm <- function(
  best,
  XtX,
  G,
  n_per_group,
  df,
  REML,
  ridge = 0,
  chol_tol = 1e-12,
  Y = NULL,
  X = NULL,
  group_w = NULL,
  w_obs = NULL,
  group = NULL
) {
  p <- nrow(best$beta)
  weighted <- !is.null(group_w)
  K <- length(n_per_group)
  n_vert <- ncol(best$beta)

  coef <- matrix(NA_real_, p, n_vert)
  se <- matrix(NA_real_, p, n_vert)
  mfit <- matrix(NA_real_, length(FASTLMM_FIT_STATS), n_vert)
  resid <- if (!is.null(Y)) matrix(NA_real_, nrow(Y), n_vert)

  for (lam in sort(unique(stats::na.omit(best$lambda)))) {
    sel <- which(best$lambda == lam)

    lp <- compute_lambda_profile(
      lam,
      XtX = XtX,
      G = G,
      n_per_group = n_per_group,
      ridge = ridge,
      chol_tol = chol_tol,
      group_w = group_w
    )
    if (is.null(lp)) {
      next
    }

    beta <- best$beta[, sel, drop = FALSE]
    sigma2 <- best$Q[sel] / df
    tau2 <- lam * sigma2

    coef[, sel] <- beta

    if (!is.null(Y)) {
      # Marginal residuals (random intercept *not* removed): for between-subject
      # terms the noise that drives the statistic includes the (smooth)
      # subject-level deviations, so this is what the smoothness estimate
      # should see. For within-subject terms it overestimates the smoothness,
      # which is conservative.
      e <- Y[, sel, drop = FALSE] - X %*% beta
      resid[, sel] <- e
    }

    if (!weighted) {
      # Var(beta_hat) = sigma^2 A^-1
      se[, sel] <- sqrt(outer(lp$Ainv_diag, sigma2))
    } else {
      # Sandwich over participants. For term a, h_a' U_k is
      # w_k sum_{i in k} (X h_a)_i e_i - (w_k c_k) (G' h_a)_k (1'e_k), and
      # lp$w already holds w_k c_k
      Ainv <- chol2inv(lp$R)
      E <- sum_rows_by_group(e, group, K)
      XH <- X %*% Ainv # n x p
      GH <- crossprod(G, Ainv) * lp$w # K x p
      se[, sel] <- t(vapply(
        seq_len(p),
        function(a) {
          sc <- sum_rows_by_group((XH[, a] * w_obs) * e, group, K) -
            GH[, a] * E
          sqrt(colSums(sc * sc) * K / (K - 1))
        },
        numeric(length(sel))
      ))
    }

    # Log-likelihood with the constants restored, for a reportable AIC
    log_lik <- -0.5 *
      (df *
        log(2 * pi) +
        df * log(sigma2) +
        lp$logdetV +
        if (REML) lp$logdetA else 0) -
      0.5 * df

    mfit[, sel] <- rbind(
      lam,
      lam / (1 + lam), # ICC
      sigma2,
      tau2,
      if (weighted) NA_real_ else -2 * log_lik + 2 * (p + 2), # AIC
      deparse.level = 0
    )
  }

  list(coef = coef, se = se, mfit = mfit, resid = resid)
}


#' @title Vertex-wise distributed LMM: per-chunk estimation
#'
#' @description
#' Core computational workhorse called by \code{\link{run_vw_fed_aggr}} for
#' each chunk of vertices. Given the pre-computed static lambda profile
#' \code{lambda_prof} and the chunk-specific sufficient statistics
#' (\eqn{X^\top Y}, \eqn{\mathbf{1}^\top Y}, \eqn{Y^\top Y}),
#' this function selects the optimal \eqn{\lambda} per vertex and returns
#' fixed-effect estimates, standard errors, p-values, and variance components.
#'
#' @details
#' For each candidate \eqn{\lambda} the dynamic quantities are:
#' \deqn{B(\lambda) = X^\top V^{-1} Y = \sum_k \bigl(X_k^\top Y_k - w_k \mathbf{x}_{k1} \mathbf{1}_k^\top Y_k \bigr)}
#' \deqn{C(\lambda) = Y^\top V^{-1} Y = \sum_k \bigl(Y_k^\top Y_k - w_k (\mathbf{1}_k^\top Y_k)^2 \bigr)}
#' where \eqn{w_k = \lambda / (1 + n_k \lambda)} is the site weight.
#' The profile (RE)ML log-likelihood is evaluated at each candidate
#' \eqn{\lambda} and the maximiser selected per vertex, then refined by
#' bracket narrowing so that the estimate is not limited to the grid
#' (see \code{search_lambda()}).
#'
#' Standard errors are derived from \eqn{\text{Var}(\hat\beta) = \hat\sigma^2 A^{-1}},
#' with \eqn{A^{-1}} obtained via \code{\link[base]{chol2inv}} from the
#' pre-computed Cholesky factor.
#'
#' @param lambda_prof List. Output of the static lambda profile loop in
#'   \code{\link{run_vw_fed_aggr}}. Each element is a named list with fields
#'   \code{lambda}, \code{w} (site weights), \code{R} (Cholesky factor of
#'   \eqn{A}), \code{logdetA}, and \code{logdetV}.
#' @param X1 List of length \eqn{K}. Each element is the column vector of
#'   row-sums of the design matrix for site \eqn{k} (\eqn{X_k^\top \mathbf{1}_{n_k}}).
#' @param XtY List of length \eqn{K}. Each element is a \eqn{p \times C} matrix
#'   \eqn{X_k^\top Y_k} for the current chunk of \eqn{C} vertices.
#' @param sumY List of length \eqn{K}. Each element is a length-\eqn{C} vector
#'   \eqn{\mathbf{1}^\top Y_k} (column sums of the outcome chunk).
#' @param YtY List of length \eqn{K}. Each element is a length-\eqn{C} vector
#'   of element-wise squared column sums \eqn{Y_k^\top Y_k}.
#' @param n_terms Integer. Number of fixed-effect terms \eqn{p}.
#' @param chunk_size Integer. Number of vertices in the current chunk \eqn{C}.
#' @param n_sites Integer. Number of sites \eqn{K}.
#' @param REML Logical. Use REML (\code{TRUE}) or ML (\code{FALSE}) likelihood.
#' @param df Integer. Residual degrees of freedom (\eqn{N - p} for REML, \eqn{N} for ML).
#' @param XtX Numeric \eqn{p \times p} matrix: the pooled design cross-product
#'   \eqn{\sum_k X_k^\top X_k}. Required.
#' @param n_per_group Integer vector of per-site sample sizes. Required.
#' @param n_refine,n_refine_rounds Refinement settings for the variance ratio,
#'   see \code{\link{lambda_search_control}}. Set \code{n_refine_rounds = 0} to
#'   select \eqn{\lambda} from the grid alone.
#' @param ridge,chol_tol Numerical stability settings, see
#'   \code{precompile_fastlmm}.
#' @param pvalue_method,min_pvalue See `fit_chunk_lm()`.
#'
#' @return A named list with four matrices, all with \eqn{C} columns:
#' \describe{
#'   \item{\code{coef}}{\eqn{p \times C} fixed-effect estimates.}
#'   \item{\code{se}}{\eqn{p \times C} standard errors.}
#'   \item{\code{p}}{\eqn{p \times C} two-sided p-values.}
#'   \item{\code{mfit}}{Fit statistics, one row per entry of
#'     \code{FASTLMM_FIT_STATS}: the variance ratio \eqn{\hat\lambda}, the
#'     ICC, \eqn{\hat\sigma^2_\varepsilon}, \eqn{\hat\tau^2} and the AIC.}
#' }
#'
#'
#' @noRd
fit_chunk_fed <- function(
  lambda_prof,
  X1,
  XtY,
  sumY,
  YtY,
  n_terms,
  chunk_size,
  n_sites,
  REML,
  df,
  XtX = NULL,
  n_per_group = NULL,
  n_refine = 8L,
  n_refine_rounds = 2L,
  ridge = 0,
  chol_tol = 1e-12,
  pvalue_method = "t",
  min_pvalue = 2^-149
) {
  # Assemble the per-site statistics into the pooled form the solver uses:
  #   XtY_all = sum_k X_k'Y_k          (p x C)
  #   S       = rows of 1'Y_k          (K x C)
  #   YtY_all = sum_k Y_k'Y_k          (C)
  # The site weights then enter through G diag(w) S, see `eval_fastlmm()`.
  XtY_all <- Reduce(`+`, XtY)
  S <- do.call(rbind, sumY)
  YtY_all <- Reduce(`+`, YtY)

  G <- do.call(cbind, X1)

  # `XtX` and `n_per_group` let the search build profiles at variance ratios
  # that are not on the grid. Without them it could only pick a grid point,
  # which leaves a discretisation error on the variance components.
  if (is.null(XtX) || is.null(n_per_group)) {
    vw_error(c(
      "x" = "{.fn fit_chunk_fed} needs {.arg XtX} and {.arg n_per_group}.",
      "i" = "They are the pooled design cross-product and the per-site sample
             sizes, used to refine the variance ratio off the grid."
    ))
  }

  best <- search_lambda(
    XtY = XtY_all,
    S = S,
    YtY = YtY_all,
    lambda_prof = lambda_prof,
    XtX = XtX,
    G = G,
    n_per_group = n_per_group,
    REML = REML,
    df = df,
    n_refine = n_refine,
    n_refine_rounds = n_refine_rounds,
    ridge = ridge,
    chol_tol = chol_tol
  )

  fin <- finish_fastlmm(
    best,
    XtX = XtX,
    G = G,
    n_per_group = n_per_group,
    df = df,
    REML = REML,
    ridge = ridge,
    chol_tol = chol_tol
  )

  # A single "dataset", so pooling only computes the p-values (as everywhere
  # else, bounded away from 0)
  pooled <- pool_chunk(
    qhat = list(fin$coef),
    se = list(fin$se),
    m = 1L,
    # The t-tests have n - p residual df whether the variance is ML or REML
    df_com = sum(n_per_group) - n_terms,
    pvalue_method = pvalue_method,
    min_pvalue = min_pvalue
  )

  list(coef = fin$coef, se = fin$se, p = pooled$p, mfit = fin$mfit)
}
