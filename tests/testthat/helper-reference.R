# Fit `formula` at every vertex with stats::lm, the brain in `vw_thickness`
ref_bx_lm <- function(formula, pheno, Y, weights = NULL) {
  lapply(seq_len(ncol(Y)), function(v) {
    d <- pheno
    d$vw_thickness <- Y[, v]
    d$.w <- if (is.null(weights)) 1 else d[[weights]]
    stats::lm(formula, data = d, weights = .w)
  })
}

expect_matches_lm <- function(formula, weights = NULL, cov = NULL) {
  td <- make_bx_data()

  tpl <- precompile_lm(
    formula,
    list(td$pheno),
    weights = weights,
    verbose = FALSE
  )
  res <- fit_chunk_lm(td$Y[tpl$keep, ], tpl, cov_eff = cov)
  ref <- ref_bx_lm(formula, td$pheno, td$Y, weights = weights)

  expect_s3_class(tpl, "vw_lm_predictor")
  expect_identical(tpl$terms, names(stats::coef(ref[[1]])))
  expect_true(all(res$ok))

  for (v in seq_along(ref)) {
    fit <- ref[[v]]
    s <- summary(fit)

    expect_equal(res$coef[, v], unname(s$coefficients[, 1]), tolerance = 1e-8)
    expect_equal(res$se[, v], unname(s$coefficients[, 2]), tolerance = 1e-8)
    expect_equal(res$p[, v], unname(s$coefficients[, 4]), tolerance = 1e-8)

    expect_equal(
      res$mfit[, v],
      c(s$r.squared, s$adj.r.squared, s$sigma, stats::AIC(fit)),
      tolerance = 1e-8
    )

    if (!is.null(cov)) {
      expect_equal(
        res$cov[1, v],
        stats::vcov(fit)[cov[1], cov[2]],
        tolerance = 1e-8
      )
    }
  }
}

naive_bx_perm <- function(formula, data_list, Y, perm, weights = NULL) {
  tpl <- precompile_lm(formula, data_list, weights = weights, verbose = FALSE)
  k <- tpl$brain_cols

  qhat <- se <- vector("list", length(data_list))

  for (i in seq_along(data_list)) {
    d <- data_list[[i]]
    d$.w <- if (is.null(weights)) 1 else d[[weights]]
    # Reduced model: everything but the brain
    red <- stats::lm(
      stats::update(formula, . ~ . - vw_thickness),
      data = d,
      weights = .w
    )
    f0 <- stats::fitted(red)
    r0 <- stats::residuals(red)

    qhat[[i]] <- se[[i]] <- matrix(NA_real_, nrow(perm), ncol(Y))

    for (pp in seq_len(nrow(perm))) {
      d$ystar <- f0 + r0[perm[pp, ]]
      for (v in seq_len(ncol(Y))) {
        d$vw_thickness <- Y[, v]
        fit <- stats::lm(
          stats::update(formula, ystar ~ .),
          data = d,
          weights = .w
        )
        s <- summary(fit)$coefficients
        qhat[[i]][pp, v] <- s[k, 1]
        se[[i]][pp, v] <- s[k, 2]
      }
    }
  }

  pool_chunk(qhat, se, m = length(data_list), df_com = tpl$df)$t
}

ref_lm <- function(Y, pheno, rhs = "age * sex", weights = NULL) {
  lapply(seq_len(ncol(Y)), function(j) {
    d <- pheno
    d$.y <- Y[, j]
    stats::lm(
      stats::as.formula(paste(".y ~", rhs)),
      data = d,
      weights = weights
    )
  })
}

# Literal Freedman-Lane: build each permuted outcome and refit the full model
naive_perm_tmaps <- function(template, k, perm, Y) {
  n <- template$n_obs
  p <- template$n_terms
  m <- template$m

  qhat <- vector("list", m)
  se <- vector("list", m)

  for (i in seq_len(m)) {
    X <- template$X[[i]]
    w <- if (is.null(template$w[[i]])) rep(1, n) else template$w[[i]]
    sw <- sqrt(w)

    XtXi <- chol2inv(chol(crossprod(X * sw)))
    H <- tcrossprod(XtXi, X) * rep(w, each = p)

    Xr <- X[, -k, drop = FALSE]

    F0 <- if (ncol(Xr) == 0L) {
      matrix(0, n, ncol(Y))
    } else {
      XrtXi <- chol2inv(chol(crossprod(Xr * sw)))
      Hr <- tcrossprod(XrtXi, Xr) * rep(w, each = ncol(Xr))
      Xr %*% (Hr %*% Y)
    }

    R0 <- Y - F0

    bb <- matrix(NA_real_, nrow(perm), ncol(Y))
    ss <- matrix(NA_real_, nrow(perm), ncol(Y))

    for (pp in seq_len(nrow(perm))) {
      Ystar <- F0 + R0[perm[pp, ], , drop = FALSE]
      b <- H %*% Ystar
      r <- Ystar - X %*% b
      rss <- colSums(w * r * r)
      bb[pp, ] <- b[k, ]
      ss[pp, ] <- sqrt(XtXi[k, k] * rss / template$df)
    }

    qhat[[i]] <- bb
    se[[i]] <- ss
  }

  pool_chunk(
    qhat = qhat,
    se = se,
    m = m,
    df_com = template$df,
    pvalue_method = "t"
  )$t
}

expect_matches_naive <- function(n, p, k, m, weighted, V = 40L, nperm = 15L) {
  template <- make_perm_template(n = n, p = p, m = m, weighted = weighted)
  expect_equal(template$n_terms, p)

  set.seed(7)
  Y <- matrix(rnorm(n * V), n, V)
  pm <- make_perm_matrix(n, nperm)

  prep <- fit_reduced_lm(template, k = k, perm_inv = pm$inv)
  got <- compute_perm_tmaps(Y, prep, m = m)

  ref <- naive_perm_tmaps(template, k = k, perm = pm$perm, Y = Y)

  expect_equal(dim(got), c(nperm, V))
  expect_equal(got, ref, tolerance = 1e-8)
}

# The fit statistics of `run_vw_fastlmm()` (rows 1-4 of `FASTLMM_FIT_STATS`)
# computed from an lme4 random-intercept fit, with the R-squared formulas of
# `extract_lmm_stats()` (Nakagawa & Schielzeth, 2013)
ref_lmer_fit_stats <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  tau2 <- vc$vcov[vc$grp != "Residual"]
  sigma2 <- vc$vcov[vc$grp == "Residual"]
  var_fix <- stats::var(stats::predict(fit, re.form = NA))
  tot <- var_fix + tau2 + sigma2
  c(
    lambda = tau2 / sigma2,
    icc = tau2 / (tau2 + sigma2),
    r2c = (var_fix + tau2) / tot,
    r2m = var_fix / tot
  )
}
