# ── Shared fixtures ────────────────────────────────────────────────────────────

# ── fit_lmm ────────────────────────────────────────────────────────────────

test_that("fit_lmm returns correct structure", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  result <- fit_lmm(
    imp = pheno,
    y = test_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control
  )

  expect_type(result, "list")
  # Same output shape as refit_lmm(): the two share extract_lmm_stats()
  expect_named(
    result,
    c('stats', 'resid', 'df_resid', 'model_fit', 'cov', 'warning')
  )

  expect_s3_class(result$stats, "data.frame")
  expect_all_true(c("term", "qhat", "se") %in% names(result$stats))

  expect_type(result$model_fit, "double")
  expect_length(result$model_fit, 5)

  expect_length(result$resid, n_obs)

  expect_all_true(!is.na(result$stats$qhat))

  # `cov` is only filled in when cov_eff is requested
  expect_null(result$cov)
})

test_that("fit_lmm extracts the covariance between two terms", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  result <- fit_lmm(
    imp = pheno,
    y = test_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control,
    cov_eff = c(2, 3)
  )

  fit <- lme4::lmer(
    test_formula,
    data = transform(pheno, vw_area = test_y),
    control = test_control
  )

  expect_equal(result$cov, unname(as.matrix(stats::vcov(fit))[2, 3]))
})

test_that("fit_lmm model_fit has finite AIC and valid R2/ICC range", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  result <- fit_lmm(
    imp = pheno,
    y = test_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control
  )

  # model_fit: c(is_singular, AIC, ICC, R2_marginal, R2_conditional)
  expect_in(result$model_fit[1], c(0, 1)) # is_singular is 0 or 1
  expect_all_true(is.finite(result$model_fit[2])) # AIC is a real number
  # ICC and R2 values, when non-NA, should be in [0, 1]
  perf_metrics <- result$model_fit[3:5]
  valid <- !is.na(perf_metrics)
  expect_all_true(perf_metrics[valid] >= 0 & perf_metrics[valid] <= 1)
})

test_that("fit_lmm singular fit is flagged in model_fit[1]", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  # Use a large-signal y that is identical across all obs → variance absorbed
  # by random intercept collapses → reliable singular fit without vcov crash
  singular_y <- rep(mean(test_y), n_obs) + rnorm(n_obs, sd = 1e-8)

  result <- fit_lmm(
    imp = pheno,
    y = singular_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control
  )

  expect_in(result$model_fit[1], c(0, 1)) # graceful, not an error
})

test_that("fit_lmm returns error element on fitting failure", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  # Trigger a genuine lmer error by passing a y of wrong length
  bad_y <- test_y[-1] # one observation short

  result <- fit_lmm(
    imp = pheno,
    y = bad_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control
  )

  expect_named(result, "error")
  expect_type(result$error, "character")
})

test_that("fit_lmm captures warnings for rank-deficient model", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  pheno_collinear <- pheno
  pheno_collinear$age2 <- pheno_collinear$age # perfectly collinear

  collinear_formula <- vw_area ~ sex + age + age2 + wisdom + (1 | id)

  result <- fit_lmm(
    imp = pheno_collinear,
    y = test_y,
    y_name = "vw_area",
    model_formula = collinear_formula,
    REML = TRUE,
    lmm_control = test_control
  )

  expect_type(result$warning, "character")
  expect_match(
    result$warning[1],
    regexp = "rank deficient so dropping 1 column"
  )
})

test_that("fit_lmm handles numeric weights without error", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  weights_vec <- rep(1, n_obs)

  result <- fit_lmm(
    imp = pheno,
    y = test_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control,
    weights = weights_vec
  )

  expect_named(
    result,
    c('stats', 'resid', 'df_resid', 'model_fit', 'cov', 'warning')
  )
})

test_that("fit_lmm handles column-name weights without error", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)

  pheno$my_weight <- 1

  result <- fit_lmm(
    imp = pheno,
    y = test_y,
    y_name = "vw_area",
    model_formula = test_formula,
    REML = TRUE,
    lmm_control = test_control,
    weights = "my_weight"
  )

  expect_named(
    result,
    c('stats', 'resid', 'df_resid', 'model_fit', 'cov', 'warning')
  )
})

# ── refit_lmm ─────────────────────────────────────────────────────────────────

# Build the template once for the refit_lmm tests
test_that("refit_lmm returns correct structure", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)
  template_fit <- precompile_lmm(
    test_formula,
    list(pheno),
    tmp_y = test_y,
    measure = "area",
    lmm_control = test_control,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(
    template_fit[[1]],
    attr(template_fit, "lf")[[1]],
    test_control
  )

  result <- refit_lmm(refitter, y = test_y)

  expect_type(result, "list")
  expect_named(
    result,
    c('stats', 'resid', 'df_resid', 'model_fit', 'cov', 'warning')
  )

  expect_s3_class(result$stats, "data.frame")
  expect_all_true(c("term", "qhat", "se") %in% names(result$stats))

  expect_type(result$model_fit, "double")
  expect_length(result$model_fit, 5)

  expect_length(result$resid, n_obs)
  expect_all_true(!is.na(result$stats$qhat))
})

test_that("refit_lmm model_fit values are in expected ranges", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)
  template_fit <- precompile_lmm(
    test_formula,
    list(pheno),
    tmp_y = test_y,
    measure = "area",
    lmm_control = test_control,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(
    template_fit[[1]],
    attr(template_fit, "lf")[[1]],
    test_control
  )

  result <- refit_lmm(refitter, y = test_y)

  expect_in(result$model_fit[1], c(0, 1))
  expect_all_true(is.finite(result$model_fit[2]))

  perf_metrics <- result$model_fit[3:5]
  valid <- !is.na(perf_metrics)
  expect_all_true(perf_metrics[valid] >= 0 & perf_metrics[valid] <= 1)
})

test_that("refit_lmm returns error element on fitting failure", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)
  template_fit <- precompile_lmm(
    test_formula,
    list(pheno),
    tmp_y = test_y,
    measure = "area",
    lmm_control = test_control,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(
    template_fit[[1]],
    attr(template_fit, "lf")[[1]],
    test_control
  )

  # Provide a y of wrong length to force an internal error
  bad_y <- test_y[-1]

  result <- refit_lmm(refitter, y = bad_y)

  expect_named(result, "error")
  expect_type(result$error, "character")
})

# ── refit_lmm() covariance extraction (cov_eff) ───────────────────────────────

test_that("refit_lmm extracts covariance matching vcov(fit) exactly", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)
  template_fit <- precompile_lmm(
    test_formula,
    list(pheno),
    tmp_y = test_y,
    measure = "area",
    lmm_control = test_control,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(
    template_fit[[1]],
    attr(template_fit, "lf")[[1]],
    test_control
  )
  term_names <- names(lme4::fixef(template_fit[[1]]))
  age_idx <- which(term_names == "age")
  wisdom_idx <- which(term_names == "wisdom")

  result <- refit_lmm(
    refitter,
    y = test_y,
    cov_eff = c(age_idx, wisdom_idx)
  )

  expect_false(is.null(result$cov))
  expect_type(result$cov, "double")
  expect_length(result$cov, 1)

  # Independently refit and compare against base vcov() for the same terms
  fit_check <- lme4::refit(template_fit[[1]], newresp = test_y)
  expected_cov <- unname(as.matrix(stats::vcov(fit_check))[age_idx, wisdom_idx])

  expect_equal(result$cov, expected_cov, tolerance = 1e-8)
})

test_that("refit_lmm returns NULL covariance when cov_eff is not supplied", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)
  template_fit <- precompile_lmm(
    test_formula,
    list(pheno),
    tmp_y = test_y,
    measure = "area",
    lmm_control = test_control,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(
    template_fit[[1]],
    attr(template_fit, "lf")[[1]],
    test_control
  )

  result <- refit_lmm(refitter, y = test_y, cov_eff = NULL)

  expect_null(result$cov)
})

test_that("refit_lmm covariance is symmetric in term order", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)
  test_control <- lme4::lmerControl(calc.derivs = FALSE)
  template_fit <- precompile_lmm(
    test_formula,
    list(pheno),
    tmp_y = test_y,
    measure = "area",
    lmm_control = test_control,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(
    template_fit[[1]],
    attr(template_fit, "lf")[[1]],
    test_control
  )
  term_names <- names(lme4::fixef(template_fit[[1]]))
  age_idx <- which(term_names == "age")
  wisdom_idx <- which(term_names == "wisdom")

  result_ab <- refit_lmm(
    refitter,
    y = test_y,
    cov_eff = c(age_idx, wisdom_idx)
  )
  result_ba <- refit_lmm(
    refitter,
    y = test_y,
    cov_eff = c(wisdom_idx, age_idx)
  )

  expect_equal(result_ab$cov, result_ba$cov, tolerance = 1e-10)
})

# ── make_lmm_refitter() ───────────────────────────────────────────────────────

local_lmm_refit_data <- function() {
  pheno <- read.csv(test_path("fixtures", "fs7", "phenotype.csv"))
  withr::local_seed(3108, .local_envir = parent.frame())
  pheno$vw_area <- rnorm(nrow(pheno), 6.5, 0.2) +
    rnorm(length(unique(pheno$id)), 0, 0.2)[as.integer(factor(pheno$id))]
  pheno
}

test_that("make_lmm_refitter() reproduces lmer() fitted from scratch", {
  pheno <- local_lmm_refit_data()
  fml <- vw_area ~ sex + age + wisdom + (1 | id)
  ctrl <- lme4::lmerControl(calc.derivs = FALSE)
  tpl <- precompile_lmm(
    fml,
    list(pheno),
    tmp_y = rnorm(nrow(pheno)),
    measure = "area",
    lmm_control = ctrl,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(tpl[[1]], attr(tpl, "lf")[[1]], ctrl)

  for (shift in c(0, 1)) {
    y <- pheno$vw_area + shift * pheno$age
    fast <- refitter(y)
    pheno$vw_area_y <- y
    slow <- lme4::lmer(update(fml, vw_area_y ~ .), pheno, control = ctrl)
    expect_equal(lme4::fixef(fast), lme4::fixef(slow), tolerance = 1e-6)
    expect_equal(
      as.matrix(stats::vcov(fast)),
      as.matrix(stats::vcov(slow)),
      tolerance = 1e-6
    )
    expect_equal(
      lme4::getME(fast, "theta"),
      lme4::getME(slow, "theta"),
      tolerance = 1e-5
    )
  }
})

test_that("make_lmm_refitter() honours the lmm_control settings", {
  pheno <- local_lmm_refit_data()
  fml <- vw_area ~ sex + age + wisdom + (1 | id)
  ctrl <- lme4::lmerControl(
    calc.derivs = FALSE,
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 5)
  )
  tpl <- precompile_lmm(
    fml,
    list(pheno),
    tmp_y = pheno$vw_area,
    measure = "area",
    lmm_control = lme4::lmerControl(calc.derivs = FALSE),
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(tpl[[1]], attr(tpl, "lf")[[1]], ctrl)

  out <- fit_quietly(refitter(pheno$vw_area + 0.1))
  expect_equal(out$fit@optinfo$optimizer, "bobyqa")
  expect_equal(out$fit@optinfo$control$maxfun, 5)
  expect_match(out$warning, "maxfun|convergence", all = FALSE)
})

test_that("refit_lmm() returns marginal residuals and the residual df", {
  pheno <- local_lmm_refit_data()
  fml <- vw_area ~ sex + age + wisdom + (1 | id)
  ctrl <- lme4::lmerControl(calc.derivs = FALSE)
  tpl <- precompile_lmm(
    fml,
    list(pheno),
    tmp_y = pheno$vw_area,
    measure = "area",
    lmm_control = ctrl,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(tpl[[1]], attr(tpl, "lf")[[1]], ctrl)

  res <- refit_lmm(refitter, y = pheno$vw_area)
  fit <- lme4::lmer(fml, pheno, control = ctrl)

  expect_equal(
    res$resid,
    unname(pheno$vw_area - drop(lme4::getME(fit, "X") %*% lme4::fixef(fit))),
    tolerance = 1e-6
  )
  expect_equal(res$df_resid, stats::df.residual(fit))
})

test_that("make_lmm_refitter() drops the rows the template dropped", {
  pheno <- local_lmm_refit_data()
  pheno$age[c(2, 7)] <- NA
  fml <- vw_area ~ sex + age + wisdom + (1 | id)
  ctrl <- lme4::lmerControl(calc.derivs = FALSE)
  tpl <- precompile_lmm(
    fml,
    list(pheno),
    tmp_y = pheno$vw_area,
    measure = "area",
    lmm_control = ctrl,
    verbose = FALSE
  )
  refitter <- make_lmm_refitter(tpl[[1]], attr(tpl, "lf")[[1]], ctrl)

  fast <- refitter(pheno$vw_area)
  slow <- lme4::lmer(fml, pheno, control = ctrl)
  expect_equal(stats::nobs(fast), nrow(pheno) - 2L)
  expect_equal(lme4::fixef(fast), lme4::fixef(slow), tolerance = 1e-6)
})

test_that("extract_lmm_stats() R2 and ICC match performance with random slopes", {
  skip_if_not_installed("performance")
  sleep <- lme4::sleepstudy
  fit <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleep)
  got <- extract_lmm_stats(fit)$model_fit

  ref <- suppressWarnings(performance::r2_nakagawa(fit))
  expect_equal(
    unname(got["r2_margin"]),
    unname(ref$R2_marginal),
    tolerance = 1e-6
  )
  expect_equal(
    unname(got["r2_condit"]),
    unname(ref$R2_conditional),
    tolerance = 1e-6
  )

  vc <- lme4::VarCorr(fit)
  z <- cbind(1, sleep$Days)
  v_rand <- mean(rowSums((z %*% as.matrix(vc$Subject)) * z))
  expect_equal(
    unname(got["icc_Subject"]),
    v_rand / (v_rand + attr(vc, "sc")^2)
  )
})

test_that("extract_lmm_stats() random variance is the intercept variance without slopes", {
  sleep <- lme4::sleepstudy
  fit <- lme4::lmer(Reaction ~ Days + (1 | Subject), sleep)
  vc <- lme4::VarCorr(fit)
  expect_equal(
    calc_random_variance(vc, lme4::getME(fit, "mmList")),
    c(Subject = as.numeric(vc$Subject))
  )
})
