# ==============================================================================
# fit_chunk_fastlmm, against lme4
# ==============================================================================

test_that("fit_chunk_fastlmm agrees with lme4::lmer", {
  skip_if_not_installed("lme4")

  dat <- make_long(n_sub = 40, n_per = 3, seed = 11)
  fml <- y ~ age + sex + (1 | id)

  ref <- lme4::lmer(fml, data = dat, REML = TRUE)
  ref_fe <- summary(ref)$coefficients

  tmpl <- precompile_fastlmm(fml, list(dat), verbose = FALSE)
  got <- fit_chunk_fastlmm(cbind(dat$y, dat$y), tmpl)

  # The coefficient difference that matters is the one relative to its own
  # standard error: anything far below 1 is inferentially irrelevant
  expect_lt(
    max(abs(got$coef[, 1] - ref_fe[, "Estimate"]) / ref_fe[, "Std. Error"]),
    0.02
  )
  expect_lt(
    max(abs(got$se[, 1] - ref_fe[, "Std. Error"]) / ref_fe[, "Std. Error"]),
    0.01
  )

  # Variance ratio and R-squared, within the grid refinement's resolution
  ref_fit <- ref_lmer_fit_stats(ref)
  expect_equal(got$mfit[1, 1], ref_fit[["lambda"]], tolerance = 0.02)
  expect_equal(got$mfit[3, 1], ref_fit[["r2c"]], tolerance = 0.005)
  expect_equal(got$mfit[4, 1], ref_fit[["r2m"]], tolerance = 0.005)
  expect_gte(got$mfit[3, 1], got$mfit[4, 1])

  # ICC is derived from lambda, so it must be internally consistent
  expect_equal(got$mfit[2, 1], got$mfit[1, 1] / (1 + got$mfit[1, 1]))

  # Marginal residuals (y - X beta), for the smoothness estimate
  expect_lt(
    max(abs(
      got$resid[, 1] -
        (dat$y - drop(lme4::getME(ref, "X") %*% lme4::fixef(ref)))
    )),
    0.05
  )

  # Every column of a replicated outcome must give the identical answer
  expect_equal(got$coef[, 1], got$coef[, 2])
})

test_that("fit_chunk_fastlmm tracks lme4 when there is no true random effect", {
  skip_if_not_installed("lme4")

  # Repeated measures with no between-group variance. NOTE: tau^2 estimated
  # from a null is a *noisy* quantity, not exactly zero -- for this draw lme4
  # itself reports tau^2 ~ 0.095 and isSingular() is FALSE. So the thing to
  # check is that we track lme4, not that we return 0.
  set.seed(3)
  id <- rep(seq_len(30), each = 3)
  n <- length(id)
  dat <- data.frame(id = paste0("s", id), age = rnorm(n))
  dat$y <- dat$age * 0.5 + rnorm(n) # no `u` term at all

  ref <- lme4::lmer(y ~ age + (1 | id), data = dat, REML = TRUE)
  ref_fit <- ref_lmer_fit_stats(ref)

  tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = FALSE)
  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  expect_equal(got$mfit[1, 1], ref_fit[["lambda"]], tolerance = 0.06)
  expect_equal(got$mfit[3, 1], ref_fit[["r2c"]], tolerance = 0.01)
  expect_equal(got$mfit[4, 1], ref_fit[["r2m"]], tolerance = 0.01)

  # Follows the mixed fit, not the least-squares one
  expect_equal(
    as.numeric(got$coef[, 1]),
    as.numeric(lme4::fixef(ref)),
    tolerance = 1e-3
  )
})

test_that("the zero boundary is reachable, i.e. lambda is not clamped", {
  # Some implementations hold the variance components away from zero (BrainStat
  # clamps at 1% of their sum), which biases tau^2 upward whenever the random
  # effect really is absent. The grid here includes lambda = 0 exactly, so a
  # genuinely singular fit is reported as such.
  set.seed(99)
  id <- rep(seq_len(30), each = 3)
  n <- length(id)

  hit_zero <- 0L

  for (r in seq_len(15)) {
    d <- data.frame(id = paste0("s", id), age = rnorm(n))
    d$y <- d$age * 0.5 + rnorm(n) # null: no random intercept
    tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(d), verbose = FALSE)
    if (fit_chunk_fastlmm(cbind(d$y), tmpl)$mfit[1, 1] == 0) {
      hit_zero <- hit_zero + 1L
    }
  }

  # Under the null roughly half of the draws should land on the boundary; this
  # only asserts that it happens at all
  expect_gt(hit_zero, 0L)
})

test_that("a fit at lambda = 0 is exactly ordinary least squares", {
  # Pin lambda to 0 so the closed form must reduce to OLS
  set.seed(3)
  id <- rep(seq_len(30), each = 3)
  n <- length(id)
  dat <- data.frame(id = paste0("s", id), age = rnorm(n))
  dat$y <- dat$age * 0.5 + rnorm(n)

  tmpl <- precompile_fastlmm(
    y ~ age + (1 | id),
    list(dat),
    verbose = FALSE,
    lambda_search = list(grid = 0, n_refine_rounds = 0L)
  )
  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  ols <- stats::lm(y ~ age, data = dat)

  expect_equal(
    as.numeric(got$coef[, 1]),
    as.numeric(coef(ols)),
    tolerance = 1e-10
  )
  expect_equal(
    as.numeric(got$se[, 1]),
    as.numeric(summary(ols)$coefficients[, 2]),
    tolerance = 1e-10
  )
  # and the residuals are then the plain OLS residuals
  expect_equal(
    as.numeric(got$resid[, 1]),
    as.numeric(resid(ols)),
    tolerance = 1e-10
  )
})

test_that("one observation per group leaves lambda unidentifiable", {
  # With K = n the marginal covariance is sigma^2 (1 + lambda) I, so the
  # likelihood is flat in lambda: every value fits identically. The fixed
  # effects are still exactly the least-squares ones, which is what matters,
  # but the variance split is arbitrary -- hence the warning at precompile time.
  set.seed(3)
  dat <- data.frame(id = paste0("s", seq_len(60)), age = rnorm(60))
  dat$y <- dat$age * 0.5 + rnorm(60)

  expect_message(
    tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = TRUE),
    regexp = "one observation per group"
  )

  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  ols <- stats::lm(y ~ age, data = dat)
  expect_equal(
    as.numeric(got$coef[, 1]),
    as.numeric(coef(ols)),
    tolerance = 1e-8
  )
})

test_that("the refined variance components land close to lme4", {
  skip_if_not_installed("lme4")

  # The absolute claim that matters: whatever route it takes, the default
  # settings must agree with `lme4` well inside the sampling uncertainty of a
  # variance component (which is of order sqrt(2/K), i.e. ~22% at K = 40).
  dat <- make_long(n_sub = 40, n_per = 3, seed = 11)
  fml <- y ~ age + sex + (1 | id)

  ref <- lme4::lmer(fml, data = dat, REML = TRUE)
  ref_lambda <- ref_lmer_fit_stats(ref)[["lambda"]]

  got <- fit_chunk_fastlmm(
    cbind(dat$y),
    precompile_fastlmm(fml, list(dat), verbose = FALSE)
  )

  expect_equal(got$mfit[1, 1], ref_lambda, tolerance = 0.02)

  # ... and turning the refinement off must be no better, so it is demonstrably
  # doing something
  raw <- fit_chunk_fastlmm(
    cbind(dat$y),
    precompile_fastlmm(
      fml,
      list(dat),
      verbose = FALSE,
      lambda_search = list(n_refine_rounds = 0L)
    )
  )
  expect_lte(
    abs(got$mfit[1, 1] - ref_lambda),
    abs(raw$mfit[1, 1] - ref_lambda)
  )
})

test_that("fit_chunk_fastlmm pools multiple imputed datasets", {
  a <- make_long(n_sub = 30, n_per = 3, seed = 5)
  b <- a
  b$age <- b$age + rnorm(nrow(b), 0, 0.05)
  c_ <- a
  c_$age <- c_$age + rnorm(nrow(c_), 0, 0.05)

  tmpl <- precompile_fastlmm(
    y ~ age + sex + (1 | id),
    list(a, b, c_),
    verbose = FALSE
  )
  expect_equal(tmpl$m, 3L)

  got <- fit_chunk_fastlmm(cbind(a$y, a$y), tmpl)

  expect_equal(dim(got$coef), c(3L, 2L))
  expect_all_true(as.vector(is.finite(got$coef)))

  # Pooling across imputations inflates the SE relative to any single one
  single <- fit_chunk_fastlmm(
    cbind(a$y),
    precompile_fastlmm(
      y ~ age + sex + (1 | id),
      list(a),
      verbose = FALSE
    )
  )
  expect_gte(got$se[2, 1], single$se[2, 1] * 0.99)
})

# ==============================================================================
test_that("fit_chunk_lm reproduces stats::lm with the brain as exposure", {
  expect_matches_lm(bmi ~ vw_thickness + age + sex)
})

test_that("... weighted", {
  expect_matches_lm(bmi ~ vw_thickness + age + sex, weights = "w")
})

test_that("... with brain interactions (closed-form 2x2 solve)", {
  expect_matches_lm(bmi ~ age + vw_thickness * sex, cov = c(3L, 5L))
  expect_matches_lm(
    bmi ~ age + vw_thickness * sex,
    weights = "w",
    cov = c(2L, 3L)
  )
})

test_that("... with many brain terms (general solve)", {
  expect_matches_lm(bmi ~ vw_thickness * sex * age, cov = c(1L, 6L))
})

test_that("... without an intercept or any covariate", {
  expect_matches_lm(bmi ~ 0 + vw_thickness)
  expect_matches_lm(bmi ~ 0 + vw_thickness + age)
})

test_that("... covariance between two covariates", {
  expect_matches_lm(bmi ~ vw_thickness + age + sex, cov = c(3L, 4L))
})

test_that("multiple imputation pools the per-imputation fits", {
  td <- make_bx_data()

  # The outcome and a covariate are "imputed"
  data_list <- lapply(1:3, function(i) {
    d <- td$pheno
    if (i > 1) {
      d$bmi <- d$bmi + stats::rnorm(nrow(d), 0, 0.2)
      d$age <- d$age + stats::rnorm(nrow(d), 0, 0.2)
    }
    d
  })

  f <- bmi ~ vw_thickness + age + sex
  tpl <- precompile_lm(f, data_list, verbose = FALSE)
  res <- fit_chunk_lm(td$Y, tpl, cov_eff = c(2L, 3L))

  refs <- lapply(data_list, function(d) ref_bx_lm(f, d, td$Y))
  qhat <- lapply(refs, function(r) sapply(r, stats::coef))
  se <- lapply(refs, function(r) {
    sapply(r, function(x) sqrt(diag(stats::vcov(x))))
  })
  pooled <- pool_chunk(qhat, se, m = 3, df_com = tpl$df)

  expect_equal(res$coef, pooled$coef, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(res$se, pooled$se, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(res$p, pooled$p, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("degenerate vertices are flagged and dropped", {
  td <- make_bx_data()
  td$Y[, 3] <- 5 # constant: collinear with the intercept
  td$Y[, 7] <- 2 * td$pheno$age # collinear with a covariate

  tpl <- precompile_lm(
    bmi ~ vw_thickness + age,
    list(td$pheno),
    verbose = FALSE
  )
  res <- fit_chunk_lm(td$Y, tpl)

  expect_identical(which(!res$ok), c(3L, 7L))
  expect_equal(ncol(res$coef), ncol(td$Y) - 2L)
  expect_equal(ncol(res$resid), ncol(td$Y) - 2L)
  expect_all_true(as.vector(is.finite(res$p)))
})

# ==============================================================================
test_that("fit_chunk_lm reproduces stats::lm (unweighted)", {
  td <- make_lm_data()
  tpl <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    verbose = FALSE
  )
  out <- fit_chunk_lm(td$Y, tpl)

  ref <- ref_lm(td$Y, td$pheno)

  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
  expect_equal(
    out$se,
    sapply(ref, function(m) summary(m)$coefficients[, 2]),
    ignore_attr = TRUE
  )
  expect_equal(
    out$p,
    sapply(ref, function(m) summary(m)$coefficients[, 4]),
    ignore_attr = TRUE
  )
  expect_equal(out$resid, sapply(ref, stats::residuals), ignore_attr = TRUE)

  # Model fit statistics: r2, r2adj, sigma, aic (in this order)
  expect_equal(out$mfit[1, ], sapply(ref, function(m) summary(m)$r.squared))
  expect_equal(out$mfit[2, ], sapply(ref, function(m) summary(m)$adj.r.squared))
  expect_equal(out$mfit[3, ], sapply(ref, function(m) summary(m)$sigma))
  expect_equal(out$mfit[4, ], sapply(ref, stats::AIC))

  expect_null(out$cov)
})

test_that("fit_chunk_lm reproduces stats::lm (weighted)", {
  td <- make_lm_data()
  tpl <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    weights = "w",
    verbose = FALSE
  )
  out <- fit_chunk_lm(td$Y, tpl)

  ref <- ref_lm(td$Y, td$pheno, weights = td$pheno$w)

  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
  expect_equal(
    out$se,
    sapply(ref, function(m) summary(m)$coefficients[, 2]),
    ignore_attr = TRUE
  )
  expect_equal(out$resid, sapply(ref, stats::residuals), ignore_attr = TRUE)
  expect_equal(out$mfit[1, ], sapply(ref, function(m) summary(m)$r.squared))
  expect_equal(out$mfit[2, ], sapply(ref, function(m) summary(m)$adj.r.squared))
  expect_equal(out$mfit[3, ], sapply(ref, function(m) summary(m)$sigma))
  expect_equal(out$mfit[4, ], sapply(ref, stats::AIC))

  # A numeric weights vector should give the same answer as the column name
  tpl2 <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    weights = td$pheno$w,
    verbose = FALSE
  )
  expect_equal(fit_chunk_lm(td$Y, tpl2)$coef, out$coef)
})

test_that("fit_chunk_lm reproduces stats::lm without an intercept", {
  td <- make_lm_data()
  tpl <- precompile_lm(
    vw_thickness ~ 0 + age + sex,
    list(td$pheno),
    verbose = FALSE
  )
  out <- fit_chunk_lm(td$Y, tpl)

  ref <- ref_lm(td$Y, td$pheno, rhs = "0 + age + sex")

  expect_false(tpl$has_intercept)
  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
  # R2 is computed on the uncentered total sum of squares here
  expect_equal(out$mfit[1, ], sapply(ref, function(m) summary(m)$r.squared))
  expect_equal(out$mfit[2, ], sapply(ref, function(m) summary(m)$adj.r.squared))
  expect_equal(out$mfit[4, ], sapply(ref, stats::AIC))
})

test_that("fit_chunk_lm extracts the covariance between two terms", {
  td <- make_lm_data()
  tpl <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    verbose = FALSE
  )
  out <- fit_chunk_lm(td$Y, tpl, cov_eff = c(2, 3))

  ref <- ref_lm(td$Y, td$pheno)

  expect_equal(dim(out$cov), c(1L, td$k))
  expect_equal(out$cov[1, ], sapply(ref, function(m) stats::vcov(m)[2, 3]))
})

test_that("fit_chunk_lm p-values follow the requested method", {
  td <- make_lm_data()
  tpl <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    verbose = FALSE
  )

  out_t <- fit_chunk_lm(td$Y, tpl, pvalue_method = "t")
  out_z <- fit_chunk_lm(td$Y, tpl, pvalue_method = "t-as-z")

  tval <- out_t$coef / out_t$se

  expect_equal(out_t$p, 2 * stats::pt(-abs(tval), df = tpl$df))
  expect_equal(out_z$p, 2 * stats::pnorm(-abs(tval)))
  # The normal approximation is anti-conservative
  expect_all_true(as.vector(out_z$p <= out_t$p))
})

# ==============================================================================
test_that("multiple imputation pooling follows Rubin's rules", {
  skip_if_not_installed("mice")

  td <- make_lm_data()

  # 4 "imputed" datasets
  set.seed(1)
  data_list <- lapply(1:4, function(i) {
    d <- td$pheno
    d$age <- d$age + stats::rnorm(td$n, 0, 0.2)
    d
  })

  tpl <- precompile_lm(vw_thickness ~ age * sex, data_list, verbose = FALSE)
  expect_identical(tpl$m, 4L)

  out <- fit_chunk_lm(td$Y, tpl)

  # Compare against mice::pool on the equivalent lm fits, vertex by vertex
  for (j in seq_len(td$k)) {
    fits <- lapply(data_list, function(d) {
      d$.y <- td$Y[, j]
      stats::lm(.y ~ age * sex, data = d)
    })
    pooled <- summary(mice::pool(fits))

    expect_equal(out$coef[, j], pooled$estimate, ignore_attr = TRUE)
    expect_equal(out$se[, j], pooled$std.error, ignore_attr = TRUE)
    expect_equal(out$p[, j], pooled$p.value, ignore_attr = TRUE)
  }

  # Fit statistics and residuals are averaged across imputed datasets
  mfit_each <- lapply(data_list, function(d) {
    tpl_i <- precompile_lm(vw_thickness ~ age * sex, list(d), verbose = FALSE)
    fit_chunk_lm(td$Y, tpl_i)$mfit
  })
  expect_equal(out$mfit, Reduce(`+`, mfit_each) / 4)
})

test_that("fit_chunk_fed matches fit_chunk_fastlmm on the same model", {
  # The federated solver groups by site and the fast LMM by participant, but
  # the algebra is shared. Given the same data they must agree.
  set.seed(5)
  K <- 6
  n_k <- c(40, 55, 33, 48, 29, 61)
  site <- rep(seq_len(K), times = n_k)
  n <- length(site)

  dat <- data.frame(site = factor(site), age = rnorm(n), sex = rbinom(n, 1, .5))
  u <- rnorm(K, 0, .7)
  dat$y <- 1 + .4 * dat$age - .3 * dat$sex + u[site] + rnorm(n)

  # fast LMM, sites as the grouping factor
  tmpl <- precompile_fastlmm(
    y ~ age + sex + (1 | site),
    list(dat),
    verbose = FALSE
  )
  fast <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  # federated, the same model via per-site sufficient statistics
  X <- stats::model.matrix(~ age + sex, dat)
  p <- ncol(X)
  Y <- cbind(dat$y)
  per_site <- function(f) lapply(seq_len(K), function(k) f(site == k))

  X1 <- per_site(function(i) matrix(colSums(X[i, , drop = FALSE]), p, 1))
  XtY <- per_site(function(i) {
    crossprod(X[i, , drop = FALSE], Y[i, , drop = FALSE])
  })
  sumY <- per_site(function(i) colSums(Y[i, , drop = FALSE]))
  YtY <- per_site(function(i) colSums(Y[i, , drop = FALSE]^2))

  XtX <- crossprod(X)
  G <- do.call(cbind, X1)
  prof <- Filter(
    Negate(is.null),
    lapply(check_lambda_grid(NULL), function(l) {
      verywise:::compute_lambda_profile(l, XtX = XtX, G = G, n_per_group = n_k)
    })
  )

  fed <- fit_chunk_fed(
    prof,
    X1,
    XtY,
    sumY,
    YtY,
    n_terms = p,
    chunk_size = 1,
    n_sites = K,
    REML = TRUE,
    df = n - p,
    XtX = XtX,
    n_per_group = n_k
  )

  expect_equal(
    as.numeric(fed$coef[, 1]),
    as.numeric(fast$coef[, 1]),
    tolerance = 1e-10
  )
  expect_equal(
    as.numeric(fed$se[, 1]),
    as.numeric(fast$se[, 1]),
    tolerance = 1e-10
  )
  expect_equal(
    as.numeric(fed$mfit[, 1]),
    as.numeric(fast$mfit[, 1]),
    tolerance = 1e-8
  )
})

test_that("fit_chunk_fastlmm tests with n - p df under ML as well as REML", {
  dat <- make_long(n_sub = 30, n_per = 2, seed = 5)
  fml <- y ~ age + sex + (1 | id)
  tmpl_ml <- precompile_fastlmm(fml, list(dat), REML = FALSE, verbose = FALSE)

  n <- nrow(dat)
  p <- tmpl_ml$n_terms
  expect_equal(tmpl_ml$df, n) # the ML variance divisor
  expect_equal(tmpl_ml$df_test, n - p)

  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl_ml)
  tval <- got$coef[, 1] / got$se[, 1]
  expect_equal(got$p[, 1], 2 * stats::pt(-abs(tval), df = n - p))
})

test_that("fit_chunk_fastlmm with participant weights is the pseudo-likelihood fit", {
  dat <- make_long(n_sub = 40, n_per = 3, seed = 8)
  dat <- dat[-c(2, 9, 10, 50), ] # unbalanced
  ids <- unique(dat$id)
  dat$w <- withr::with_seed(2, runif(length(ids), 0.3, 4))[match(dat$id, ids)]
  fml <- y ~ age + sex + (1 | id)
  tmpl <- precompile_fastlmm(
    fml,
    list(dat),
    REML = FALSE,
    weights = "w",
    lambda_search = lambda_search_control(n_refine_rounds = 6),
    verbose = FALSE
  )
  expect_equal(tmpl$df, sum(dat$w))
  expect_equal(tmpl$df_test, length(ids) - 1)

  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)
  X <- stats::model.matrix(~ age + sex, dat)
  ref <- ref_weighted_ri(X, dat$y, dat$id, dat$w)
  expect_equal(got$coef[, 1], ref$coef, tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(got$se[, 1], ref$se, tolerance = 1e-5, ignore_attr = TRUE)
  # lambda (and through it the conditional R-squared) to the resolution of
  # the refined search
  expect_equal(got$mfit[1, 1], ref$lambda, tolerance = 1e-4)
  # R-squared over the weighted (target) population
  fx <- drop(X %*% ref$coef)
  var_fix <- sum(dat$w * (fx - weighted.mean(fx, dat$w))^2) / (sum(dat$w) - 1)
  tot <- var_fix + (1 + ref$lambda) * ref$sigma2
  expect_equal(got$mfit[4, 1], var_fix / tot, tolerance = 1e-5)
  expect_equal(
    got$mfit[3, 1],
    (var_fix + ref$lambda * ref$sigma2) / tot,
    tolerance = 1e-4
  )
  expect_equal(got$mfit[5, 1], NA_real_) # no AIC for a pseudo-likelihood
  tval <- got$coef[, 1] / got$se[, 1]
  expect_equal(got$p[, 1], 2 * stats::pt(-abs(tval), df = length(ids) - 1))

  # Scale invariant; and weights of one are the unweighted ML fit
  dat$w10 <- 10 * dat$w
  dat$one <- 1
  fit_w <- function(w) {
    fit_chunk_fastlmm(
      cbind(dat$y),
      precompile_fastlmm(
        fml,
        list(dat),
        REML = FALSE,
        weights = w,
        verbose = FALSE
      )
    )
  }
  expect_equal(fit_w("w10")$coef, fit_w("w")$coef)
  expect_equal(fit_w("w10")$se, fit_w("w")$se)
  expect_equal(
    fit_w("one")$coef,
    fit_chunk_fastlmm(
      cbind(dat$y),
      precompile_fastlmm(fml, list(dat), REML = FALSE, verbose = FALSE)
    )$coef
  )
})

# ==============================================================================
# Robust standard errors (se_type = "robust")
# ==============================================================================

test_that("fit_chunk_lm robust standard errors match the sandwich formula", {
  td <- make_lm_data()
  X <- stats::model.matrix(~ age * sex, td$pheno)

  tpl <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    weights = "w",
    se_type = "robust",
    verbose = FALSE
  )
  out <- fit_chunk_lm(td$Y, tpl, cov_eff = c(2, 4))
  for (v in seq_len(td$k)) {
    V <- ref_sandwich(X, td$Y[, v], w = td$pheno$w)
    expect_equal(out$se[, v], sqrt(diag(V)), ignore_attr = TRUE)
    expect_equal(out$cov[, v], V[2, 4])
  }
  # The tests keep the model's residual degrees of freedom
  expect_equal(
    out$p,
    2 * stats::pt(-abs(out$coef / out$se), td$n - ncol(X))
  )
})

test_that("fit_chunk_lm robust standard errors match with the brain as exposure", {
  td <- make_lm_data()
  td$pheno$bmi <- stats::rnorm(td$n)

  tpl <- precompile_lm(
    bmi ~ vw_thickness * sex + age,
    list(td$pheno),
    weights = "w",
    se_type = "robust",
    verbose = FALSE
  )
  # A brain term with a covariate, and two covariates
  out_bz <- fit_chunk_lm(td$Y, tpl, cov_eff = c(2, 4))
  out_zz <- fit_chunk_lm(td$Y, tpl, cov_eff = c(1, 3))
  for (v in seq_len(td$k)) {
    d <- td$pheno
    d$vw_thickness <- td$Y[, v]
    X <- stats::model.matrix(~ vw_thickness * sex + age, d)[, tpl$terms]
    V <- ref_sandwich(X, d$bmi, w = d$w)
    expect_equal(out_bz$se[, v], sqrt(diag(V)), ignore_attr = TRUE)
    expect_equal(out_bz$cov[, v], V[2, 4])
    expect_equal(out_zz$cov[, v], V[1, 3])
  }
})

test_that("model-based standard errors are unchanged by default", {
  td <- make_lm_data()
  a <- fit_chunk_lm(
    td$Y,
    precompile_lm(vw_thickness ~ age, list(td$pheno), verbose = FALSE)
  )
  b <- fit_chunk_lm(
    td$Y,
    precompile_lm(
      vw_thickness ~ age,
      list(td$pheno),
      se_type = "model",
      verbose = FALSE
    )
  )
  expect_equal(a, b)
})
