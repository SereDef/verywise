test_that("pool_chunk matches pool_vertex on the same input", {
  # 3 imputations, 2 terms, 4 vertices
  set.seed(42)
  qhat <- lapply(1:3, function(i) matrix(stats::rnorm(8), nrow = 2))
  se <- lapply(1:3, function(i) matrix(stats::runif(8, 0.1, 0.5), nrow = 2))

  fast <- pool_chunk(qhat, se, m = 3, df_com = 50, pvalue_method = "t")

  for (v in 1:4) {
    # Re-shape into the one-vertex-at-a-time format pool_vertex expects
    out_stats <- lapply(1:3, function(i) {
      list(
        stats = data.frame(
          term = c("a", "b"),
          qhat = qhat[[i]][, v],
          se = se[[i]][, v]
        ),
        resid = c(0, 0),
        df_resid = 50,
        model_fit = c(0),
        warning = character(0)
      )
    })
    slow <- pool_vertex(out_stats, m = 3, n_terms = 2)

    expect_equal(fast$coef[, v], slow$coef)
    expect_equal(fast$se[, v], slow$se)
    expect_equal(fast$p[, v], slow$p)
  }
})

# Create mock out_stats for 2 imputations
test_that("pool_vertex returns pooled stats for valid input", {
  out_stats <- list(
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(1, 2, 3),
        se = rep(0.5, 3)
      ),
      resid = c(1, 2, 3),
      model_fit = c(0, 1.5, 0, 0.1, 0.1),
      warning = character(0)
    ),
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(0.9, 2.1, 3.4),
        se = rep(0.6, 3)
      ),
      resid = c(2, 3, 4),
      model_fit = c(1, 3, 0.1, 0.4, 0.5),
      warning = character(0)
    )
  )

  result <- pool_vertex(out_stats, m = 2, n_terms = 3)
  expect_named(result, c('coef', 'se', 'p', 'resid', 'mfit', 'cov', 'warning'))
  expect_type(result$coef, "double")
  expect_type(result$se, "double")
  expect_type(result$p, "double")
  expect_type(result$mfit, "double")
  expect_true(is.matrix(result$resid) || is.numeric(result$resid))
  expect_equal(result$warning, "")
})

test_that("pool_vertex returns warning string if warnings present", {
  out_stats <- list(
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(1, 2, 3),
        se = rep(0.5, 3)
      ),
      resid = c(1, 2, 3),
      model_fit = c(0, 1.5, 0, 0.1, 0.1),
      warning = character(0)
    ),
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(0.9, 2.1, 3.4),
        se = rep(0.6, 3)
      ),
      resid = c(2, 3, 4),
      model_fit = c(1, 3, 0.1, 0.4, 0.5),
      warning = character(0)
    )
  )
  out_stats_with_warning <- out_stats
  out_stats_with_warning[[1]]$warning <- "Convergence warning"

  result <- pool_vertex(out_stats_with_warning, m = 2, n_terms = 3)
  expect_type(result$warning, "character")
  expect_match(result$warning, "Convergence warning")
})

test_that("pool_vertex returns error info and empty output if errors present", {
  out_stats <- list(
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(1, 2, 3),
        se = rep(0.5, 3)
      ),
      resid = c(1, 2, 3),
      model_fit = c(0, 1.5, 0, 0.1, 0.1),
      warning = character(0)
    ),
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(0.9, 2.1, 3.4),
        se = rep(0.6, 3)
      ),
      resid = c(2, 3, 4),
      model_fit = c(1, 3, 0.1, 0.4, 0.5),
      warning = character(0)
    )
  )
  out_stats_with_error <- out_stats
  out_stats_with_error[[3]] <- list(error = 'You suck')

  result <- pool_vertex(out_stats_with_error, m = 3, n_terms = 3)
  expect_type(result, "character")
  expect_match(result, "1 / 3 imputations failed. Errors: You suck")
})

test_that("compute_barnard_rubin_df returns finite degrees of freedom", {
  df <- compute_barnard_rubin_df(lambda = 0.5, m = 5, dfcom = 100)
  expect_type(df, "double")
  expect_gt(df, 0)
})

test_that("compute_barnard_rubin_df tends to the complete-data df as lambda goes to 0", {
  dfcom <- 100
  expect_equal(
    compute_barnard_rubin_df(lambda = c(0, 1e-12), m = 5, dfcom = dfcom),
    rep((dfcom + 1) / (dfcom + 3) * dfcom, 2)
  )
})

test_that("compute_barnard_rubin_df handles infinite dfcom", {
  df <- compute_barnard_rubin_df(lambda = 0.5, m = 5, dfcom = Inf)
  expect_type(df, "double")
})

# ── pool_vertex() covariance pooling (cov_eff) ────────────────────────────────────

test_that("pool_vertex passes covariance through unchanged when m = 1 (no pooling)", {
  single_out_stats <- list(
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(1, 2, 3),
        se = rep(0.5, 3)
      ),
      cov = 0.042,
      resid = c(1, 2, 3),
      model_fit = c(0, 1.5, 0, 0.1, 0.1),
      warning = character(0)
    )
  )

  result <- pool_vertex(single_out_stats, m = 1, n_terms = 3, cov_eff = c(2, 3))

  expect_equal(result$cov, 0.042)
})

test_that("pool_vertex pools covariance across imputations using Rubin's rules", {
  cov_vals <- c(0.04, 0.06)
  out_stats_cov <- make_out_stats_with_cov(cov_vals)

  result <- pool_vertex(out_stats_cov, m = 2, n_terms = 3, cov_eff = c(2, 3))

  # Manually reproduce the pooling formula used inside pool_vertex()
  qbar <- matrix(
    do.call(rbind, lapply(out_stats_cov, `[[`, "stats"))$qhat,
    nrow = 3
  )
  ubar_cov <- mean(cov_vals)
  b_cov <- stats::cov(qbar[2, ], qbar[3, ])
  expected_cov <- ubar_cov + (1 + 1 / 2) * b_cov

  expect_equal(result$cov, expected_cov, tolerance = 1e-10)
})

test_that("pool_vertex returns NULL covariance when cov_eff is not supplied, even with valid cov data", {
  out_stats_cov <- make_out_stats_with_cov(c(0.04, 0.06))

  result <- pool_vertex(out_stats_cov, m = 2, n_terms = 3, cov_eff = NULL)

  expect_null(result$cov)
  # Other pooled quantities should be unaffected by the missing cov_eff
  expect_type(result$coef, "double")
  expect_type(result$se, "double")
})

test_that("pool_vertex covariance pooling handles NA covariance values gracefully", {
  out_stats_cov <- make_out_stats_with_cov(c(NA_real_, 0.06))

  result <- pool_vertex(out_stats_cov, m = 2, n_terms = 3, cov_eff = c(2, 3))

  # ubar_cov uses na.rm = TRUE internally, so this should not be NA/NaN
  expect_false(is.na(result$cov))
})

test_that("pool_vertex matches mice::pool() on lmer fits", {
  # mice < 3.20 bounds lambda below by 1e-4, which changes the df of terms
  # with (almost) no between-imputation variance
  skip_if_not_installed("mice", "3.20.0")
  skip_if_not_installed("lme4")

  withr::local_seed(11)
  n_sub <- 60
  dat <- data.frame(
    id = factor(rep(seq_len(n_sub), each = 3)),
    t = rep(0:2, n_sub),
    x = rep(stats::rnorm(n_sub), each = 3)
  )
  dat$y <- 1 +
    0.3 * dat$t +
    0.2 * dat$x +
    rep(stats::rnorm(n_sub), each = 3) +
    stats::rnorm(nrow(dat))
  dat$x[sample(nrow(dat), 40)] <- NA
  imp <- suppressWarnings(mice::mice(dat, m = 4, printFlag = FALSE, seed = 1))

  fits <- lapply(seq_len(4), function(i) {
    lme4::lmer(y ~ t + x + (1 | id), data = mice::complete(imp, i))
  })
  out_stats <- lapply(fits, extract_lmm_stats)
  got <- pool_vertex(out_stats, m = 4, n_terms = 3)

  # mice's own Barnard-Rubin pooling, with dfcom = df.residual() as in
  # mice:::get.dfcom()
  dfcom <- stats::df.residual(fits[[1]])
  for (j in 1:3) {
    ref <- mice::pool.scalar(
      Q = vapply(fits, \(f) lme4::fixef(f)[j], numeric(1)),
      U = vapply(fits, \(f) as.matrix(stats::vcov(f))[j, j], numeric(1)),
      n = dfcom + 1,
      k = 1
    )
    expect_equal(unname(got$coef[j]), ref$qbar, tolerance = 1e-10)
    expect_equal(unname(got$se[j]), sqrt(ref$t), tolerance = 1e-10)
    expect_equal(
      unname(got$p[j]),
      2 * stats::pt(-abs(ref$qbar / sqrt(ref$t)), df = ref$df),
      tolerance = 1e-10
    )
  }
})

test_that("pool_vertex uses the residual df of the model when m = 1", {
  out_stats <- list(list(
    stats = data.frame(term = c("a", "b"), qhat = c(1, 0.5), se = c(0.5, 0.25)),
    resid = c(0, 0),
    df_resid = 12,
    model_fit = c(0),
    warning = character(0)
  ))
  got <- pool_vertex(out_stats, m = 1, n_terms = 2)
  expect_equal(unname(got$p), 2 * stats::pt(-2, df = 12) * c(1, 1))
})
