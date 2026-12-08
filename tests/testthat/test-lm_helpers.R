# Numerical validation of the "fast" linear model machinery against stats::lm
# (no FreeSurfer / brain data needed here)

make_test_data <- function(n = 120, k = 5, seed = 3108) {
  set.seed(seed)
  pheno <- data.frame(
    age = stats::rnorm(n),
    sex = factor(sample(c("Male", "Female"), n, replace = TRUE)),
    w = stats::runif(n, 0.5, 2)
  )
  # k "vertices", a couple of which are related to age
  Y <- matrix(stats::rnorm(n * k), nrow = n, ncol = k) +
    pheno$age %o% seq(-1, 1, length.out = k)

  list(pheno = pheno, Y = Y, n = n, k = k)
}

ref_lm <- function(Y, pheno, rhs = "age * sex", weights = NULL) {
  lapply(seq_len(ncol(Y)), function(j) {
    d <- pheno
    d$.y <- Y[, j]
    stats::lm(stats::as.formula(paste(".y ~", rhs)), data = d, weights = weights)
  })
}

# ==============================================================================
test_that("precompile_lm refuses mixed model formulas", {

  d <- make_test_data()$pheno
  d$id <- seq_len(nrow(d))

  expect_error(
    precompile_lm(vw_thickness ~ age + (1 | id), list(d), verbose = FALSE),
    regexp = "random-effect"
  )
})

test_that("precompile_lm catches rank deficient and inconsistent designs", {

  d <- make_test_data()$pheno
  d$age2 <- d$age # perfectly collinear

  expect_error(
    precompile_lm(vw_thickness ~ age + age2, list(d), verbose = FALSE),
    regexp = "rank deficient"
  )

  # Inconsistent missing data pattern across "imputations"
  d1 <- d; d1$age[1] <- NA
  d2 <- d; d2$age[2] <- NA

  expect_error(
    precompile_lm(vw_thickness ~ age + sex, list(d1, d2), verbose = FALSE),
    regexp = "Missing pattern is inconsistent"
  )

  # Invalid weights
  d3 <- d; d3$w[3] <- 0
  expect_error(
    precompile_lm(vw_thickness ~ age, list(d3), weights = "w", verbose = FALSE),
    regexp = "strictly positive"
  )
})

test_that("precompile_lm template matches the model it describes", {

  td <- make_test_data()
  tpl <- precompile_lm(vw_thickness ~ age * sex, list(td$pheno), verbose = FALSE)

  expect_s3_class(tpl, "vw_lm_template")
  expect_identical(tpl$terms, unpack_formula(vw_thickness ~ age * sex, td$pheno))
  expect_equal(tpl$n_obs, td$n)
  expect_identical(tpl$n_terms, 4L)
  expect_equal(tpl$df, td$n - 4L)
  expect_true(tpl$has_intercept)
  expect_identical(tpl$m, 1L)
})

# ==============================================================================
test_that("fit_chunk_lm reproduces stats::lm (unweighted)", {

  td <- make_test_data()
  tpl <- precompile_lm(vw_thickness ~ age * sex, list(td$pheno), verbose = FALSE)
  out <- fit_chunk_lm(td$Y, tpl)

  ref <- ref_lm(td$Y, td$pheno)

  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
  expect_equal(out$se,
               sapply(ref, function(m) summary(m)$coefficients[, 2]),
               ignore_attr = TRUE)
  expect_equal(out$p,
               sapply(ref, function(m) summary(m)$coefficients[, 4]),
               ignore_attr = TRUE)
  expect_equal(out$resid, sapply(ref, stats::residuals), ignore_attr = TRUE)

  # Model fit statistics: r2, r2adj, sigma, aic (in this order)
  expect_equal(out$mfit[1, ], sapply(ref, function(m) summary(m)$r.squared))
  expect_equal(out$mfit[2, ], sapply(ref, function(m) summary(m)$adj.r.squared))
  expect_equal(out$mfit[3, ], sapply(ref, function(m) summary(m)$sigma))
  expect_equal(out$mfit[4, ], sapply(ref, stats::AIC))

  expect_null(out$cov)
})

test_that("fit_chunk_lm reproduces stats::lm (weighted)", {

  td <- make_test_data()
  tpl <- precompile_lm(vw_thickness ~ age * sex, list(td$pheno),
                       weights = "w", verbose = FALSE)
  out <- fit_chunk_lm(td$Y, tpl)

  ref <- ref_lm(td$Y, td$pheno, weights = td$pheno$w)

  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
  expect_equal(out$se,
               sapply(ref, function(m) summary(m)$coefficients[, 2]),
               ignore_attr = TRUE)
  expect_equal(out$resid, sapply(ref, stats::residuals), ignore_attr = TRUE)
  expect_equal(out$mfit[1, ], sapply(ref, function(m) summary(m)$r.squared))
  expect_equal(out$mfit[2, ], sapply(ref, function(m) summary(m)$adj.r.squared))
  expect_equal(out$mfit[3, ], sapply(ref, function(m) summary(m)$sigma))
  expect_equal(out$mfit[4, ], sapply(ref, stats::AIC))

  # A numeric weights vector should give the same answer as the column name
  tpl2 <- precompile_lm(vw_thickness ~ age * sex, list(td$pheno),
                        weights = td$pheno$w, verbose = FALSE)
  expect_equal(fit_chunk_lm(td$Y, tpl2)$coef, out$coef)
})

test_that("fit_chunk_lm reproduces stats::lm without an intercept", {

  td <- make_test_data()
  tpl <- precompile_lm(vw_thickness ~ 0 + age + sex, list(td$pheno),
                       verbose = FALSE)
  out <- fit_chunk_lm(td$Y, tpl)

  ref <- ref_lm(td$Y, td$pheno, rhs = "0 + age + sex")

  expect_false(tpl$has_intercept)
  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
  # R2 is computed on the uncentered total sum of squares here
  expect_equal(out$mfit[1, ], sapply(ref, function(m) summary(m)$r.squared))
  expect_equal(out$mfit[2, ], sapply(ref, function(m) summary(m)$adj.r.squared))
  expect_equal(out$mfit[4, ], sapply(ref, stats::AIC))
})

test_that("precompile_lm drops incomplete observations like stats::lm", {

  td <- make_test_data()
  pheno <- td$pheno
  pheno$age[c(3, 17, 50)] <- NA

  tpl <- precompile_lm(vw_thickness ~ age * sex, list(pheno), verbose = FALSE)

  expect_identical(tpl$keep, which(stats::complete.cases(pheno[c("age", "sex")])))
  expect_equal(tpl$n_obs, td$n - 3L)

  out <- fit_chunk_lm(td$Y[tpl$keep, , drop = FALSE], tpl)
  ref <- ref_lm(td$Y, pheno)

  expect_identical(tpl$df, stats::df.residual(ref[[1]]))
  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
})

test_that("fit_chunk_lm extracts the covariance between two terms", {

  td <- make_test_data()
  tpl <- precompile_lm(vw_thickness ~ age * sex, list(td$pheno), verbose = FALSE)
  out <- fit_chunk_lm(td$Y, tpl, cov_eff = c(2, 3))

  ref <- ref_lm(td$Y, td$pheno)

  expect_equal(dim(out$cov), c(1L, td$k))
  expect_equal(out$cov[1, ], sapply(ref, function(m) stats::vcov(m)[2, 3]))
})

test_that("fit_chunk_lm p-values follow the requested method", {

  td <- make_test_data()
  tpl <- precompile_lm(vw_thickness ~ age * sex, list(td$pheno), verbose = FALSE)

  out_t <- fit_chunk_lm(td$Y, tpl, pvalue_method = "t")
  out_z <- fit_chunk_lm(td$Y, tpl, pvalue_method = "t-as-z")

  tval <- out_t$coef / out_t$se

  expect_equal(out_t$p, 2 * stats::pt(-abs(tval), df = tpl$df))
  expect_equal(out_z$p, 2 * stats::pnorm(-abs(tval)))
  # The normal approximation is anti-conservative
  expect_true(all(out_z$p <= out_t$p))
})

# ==============================================================================
test_that("multiple imputation pooling follows Rubin's rules", {

  skip_if_not_installed("mice")

  td <- make_test_data()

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

test_that("pool_chunk matches pool_vertex on the same input", {

  # 3 imputations, 2 terms, 4 vertices
  set.seed(42)
  qhat <- lapply(1:3, function(i) matrix(stats::rnorm(8), nrow = 2))
  se <- lapply(1:3, function(i) matrix(stats::runif(8, 0.1, 0.5), nrow = 2))

  fast <- pool_chunk(qhat, se, m = 3, pvalue_method = "t-as-z")

  for (v in 1:4) {
    # Re-shape into the one-vertex-at-a-time format pool_vertex expects
    out_stats <- lapply(1:3, function(i) {
      list(stats = data.frame(term = c("a", "b"),
                              qhat = qhat[[i]][, v],
                              se = se[[i]][, v]),
           resid = c(0, 0), model_fit = c(0), warning = character(0))
    })
    slow <- pool_vertex(out_stats, m = 3, n_terms = 2)

    expect_equal(fast$coef[, v], slow$coef)
    expect_equal(fast$se[, v], slow$se)
    expect_equal(fast$p[, v], slow$p)
  }
})
