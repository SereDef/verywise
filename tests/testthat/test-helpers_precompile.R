# ==============================================================================
# precompile_fastlmm
# ==============================================================================

test_that("precompile_fastlmm builds the design and the variance profile", {
  dat <- make_long()
  tmpl <- precompile_fastlmm(
    y ~ age + sex + (1 | id),
    list(dat),
    verbose = FALSE
  )

  expect_s3_class(tmpl, "vw_fastlmm_template")
  expect_equal(tmpl$terms, c("(Intercept)", "age", "sex"))
  expect_equal(tmpl$n_terms, 3L)
  expect_equal(tmpl$n_obs, nrow(dat))
  expect_equal(tmpl$n_groups, 20L)
  expect_equal(tmpl$df, nrow(dat) - 3L) # REML
  expect_all_true(tmpl$n_per_group == 3L)

  # The grouping is recoded to a contiguous 1..K index, whatever the labels were
  expect_setequal(tmpl$group, seq_len(20L))
  expect_equal(length(tmpl$group_levels), 20L)

  # G holds the group sums of the design rows
  G <- tmpl$fits[[1]]$G
  expect_equal(dim(G), c(3L, 20L))
  expect_equal(G[1, ], tmpl$n_per_group) # intercept column sums = n_k

  # One profile entry per usable lambda
  expect_gt(tmpl$n_lambda, 10L)
  expect_all_true(vapply(
    tmpl$fits[[1]]$lambda_prof,
    function(lp) !is.null(lp$R),
    logical(1)
  ))
})

test_that("precompile_fastlmm uses n_obs for df under ML", {
  dat <- make_long()
  tmpl <- precompile_fastlmm(
    y ~ age + (1 | id),
    list(dat),
    REML = FALSE,
    verbose = FALSE
  )
  expect_equal(tmpl$df, nrow(dat))
})

test_that("precompile_fastlmm rejects degenerate groupings", {
  dat <- make_long()

  # A single group gives nothing to vary
  one <- dat
  one$id <- "only"
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_fastlmm(y ~ age + (1 | id), list(one), verbose = FALSE)
  )

  # Missing grouping variable
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_fastlmm(y ~ age + (1 | nope), list(dat), verbose = FALSE)
  )
})

test_that("precompile_fastlmm warns when every group has one observation", {
  dat <- make_long(n_sub = 20, n_per = 1)
  expect_message(
    precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = TRUE),
    regexp = "one observation per group"
  )
})

test_that("precompile_fastlmm requires a consistent grouping across imputations", {
  a <- make_long()
  b <- a
  b$id <- sample(b$id) # same labels, different assignment

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_fastlmm(y ~ age + (1 | id), list(a, b), verbose = FALSE)
  )
})

test_that("precompile_fastlmm rejects unsuitable participant weights", {
  dat <- make_long(n_sub = 10, n_per = 2)
  dat$w <- seq_len(nrow(dat))
  dat$wp <- as.integer(factor(dat$id))
  expect_snapshot(error = TRUE, {
    precompile_fastlmm(
      y ~ age + (1 | id),
      list(dat),
      weights = "wp",
      verbose = FALSE
    )
    precompile_fastlmm(
      y ~ age + (1 | id),
      list(dat),
      REML = FALSE,
      weights = "w",
      verbose = FALSE
    )
  })
})

test_that("precompile_fastlmm rejects a rank-deficient design", {
  dat <- make_long()
  dat$dup <- dat$age
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_fastlmm(y ~ age + dup + (1 | id), list(dat), verbose = FALSE)
  )
})

test_that("observations with a missing outcome are dropped", {
  td <- make_bx_data()
  td$pheno$bmi[c(2, 9)] <- NA
  td$pheno$age[5] <- NA

  tpl <- precompile_lm(
    bmi ~ vw_thickness + age,
    list(td$pheno),
    verbose = FALSE
  )
  expect_identical(tpl$keep, setdiff(seq_len(nrow(td$pheno)), c(2L, 5L, 9L)))

  res <- fit_chunk_lm(td$Y[tpl$keep, ], tpl)
  ref <- ref_bx_lm(bmi ~ vw_thickness + age, td$pheno, td$Y)

  expect_equal(
    res$coef,
    sapply(ref, stats::coef),
    tolerance = 1e-8,
    ignore_attr = TRUE
  )
})

test_that("the brain must enter the model linearly", {
  d <- make_bx_data()$pheno

  for (f in list(
    bmi ~ log(vw_thickness) + age,
    bmi ~ poly(vw_thickness, 2) + age,
    bmi ~ I(vw_thickness^2) + age,
    bmi ~ scale(vw_thickness) + age
  )) {
    expect_snapshot(
      error = TRUE,
      transform = scrub_snapshot,
      precompile_lm(f, list(d), verbose = FALSE)
    )
  }

  # A linear rescaling is fine
  expect_no_error(precompile_lm(
    bmi ~ I(2 * vw_thickness) + age,
    list(d),
    verbose = FALSE
  ))
})

test_that("the outcome must be numeric", {
  d <- make_bx_data()$pheno
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_lm(sex ~ vw_thickness + age, list(d), verbose = FALSE)
  )
})

# Numerical validation of the "fast" linear model machinery against stats::lm
# (no FreeSurfer / brain data needed here)

# ==============================================================================
test_that("precompile_lm refuses mixed model formulas", {
  d <- make_lm_data()$pheno
  d$id <- seq_len(nrow(d))

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_lm(vw_thickness ~ age + (1 | id), list(d), verbose = FALSE)
  )
})

test_that("precompile_lm catches rank deficient and inconsistent designs", {
  d <- make_lm_data()$pheno
  d$age2 <- d$age # perfectly collinear

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_lm(vw_thickness ~ age + age2, list(d), verbose = FALSE)
  )

  # Inconsistent missing data pattern across "imputations"
  d1 <- d
  d1$age[1] <- NA
  d2 <- d
  d2$age[2] <- NA

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_lm(vw_thickness ~ age + sex, list(d1, d2), verbose = FALSE)
  )

  # Invalid weights
  d3 <- d
  d3$w[3] <- 0
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    precompile_lm(vw_thickness ~ age, list(d3), weights = "w", verbose = FALSE)
  )
})

test_that("precompile_lm template matches the model it describes", {
  td <- make_lm_data()
  tpl <- precompile_lm(
    vw_thickness ~ age * sex,
    list(td$pheno),
    verbose = FALSE
  )

  expect_s3_class(tpl, "vw_lm_outcome")
  expect_identical(
    tpl$terms,
    unpack_formula(vw_thickness ~ age * sex, td$pheno)
  )
  expect_equal(tpl$n_obs, td$n)
  expect_identical(tpl$n_terms, 4L)
  expect_equal(tpl$df, td$n - 4L)
  expect_true(tpl$has_intercept)
  expect_identical(tpl$m, 1L)
})

test_that("precompile_lm drops incomplete observations like stats::lm", {
  td <- make_lm_data()
  pheno <- td$pheno
  pheno$age[c(3, 17, 50)] <- NA

  tpl <- precompile_lm(vw_thickness ~ age * sex, list(pheno), verbose = FALSE)

  expect_identical(
    tpl$keep,
    which(stats::complete.cases(pheno[c("age", "sex")]))
  )
  expect_equal(tpl$n_obs, td$n - 3L)

  out <- fit_chunk_lm(td$Y[tpl$keep, , drop = FALSE], tpl)
  ref <- ref_lm(td$Y, pheno)

  expect_identical(tpl$df, stats::df.residual(ref[[1]]))
  expect_equal(out$coef, sapply(ref, stats::coef), ignore_attr = TRUE)
})

# ── precompile_lmm ──────────────────────────────────────────────────────────

test_that("precompile_lmm returns a list of lmerMod objects", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)

  pheno$vw_area <- test_y

  # Wrap pheno in a list to mimic imp2list() output (3 imputations)
  data_list <- list(pheno, pheno, pheno)

  result <- precompile_lmm(
    formula = test_formula,
    data_list = data_list,
    tmp_y = test_y,
    measure = "area",
    verbose = FALSE
  )

  expect_type(result, "list")
  expect_length(result, 3)
  expect_all_true(sapply(result, inherits, "lmerMod"))
})

test_that("precompile_lmm output contains vw_<measure> as the response variable", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_y <- rnorm(n_obs, mean = 6.5, sd = 0.2)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)

  data_list <- list(pheno, pheno)

  result <- precompile_lmm(
    formula = test_formula,
    data_list = data_list,
    tmp_y = test_y,
    measure = "area",
    verbose = FALSE
  )

  # formula() on a lmerMod returns the model formula; [[2]] is the lhs (response)
  fitted_response <- as.character(formula(result[[1]])[[2]])
  expect_equal(fitted_response, "vw_area")
})
