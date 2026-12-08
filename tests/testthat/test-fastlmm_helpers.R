# ==============================================================================
# unpack_fastlmm_formula
#
# This is the validity gate. `run_vw_lmm()` accepts arbitrary lme4 formulas, so
# the closed form has to refuse everything it cannot actually solve rather than
# fit something else quietly.
# ==============================================================================

test_that("unpack_fastlmm_formula accepts a single random intercept", {

  got <- unpack_fastlmm_formula(vw_thickness ~ age + sex + (1 | id))

  expect_equal(got$group, "id")
  expect_equal(deparse(got$formula), deparse(vw_thickness ~ age + sex))
})


test_that("unpack_fastlmm_formula keeps interactions in the fixed part", {

  got <- unpack_fastlmm_formula(vw_area ~ age * sex + site + (1 | participant))

  expect_equal(got$group, "participant")
  expect_true(grepl("age \\* sex", deparse(got$formula)))
})


test_that("unpack_fastlmm_formula rejects a model with no random effect", {
  expect_error(unpack_fastlmm_formula(vw_area ~ age + sex),
               regexp = "no random effect")
  # ... and points at the single-level pipeline
  expect_error(unpack_fastlmm_formula(vw_area ~ age), regexp = "run_vw_lm")
})


test_that("unpack_fastlmm_formula rejects random slopes", {
  expect_error(unpack_fastlmm_formula(vw_area ~ age + (age | id)),
               regexp = "random .*slope|slope")
  expect_error(unpack_fastlmm_formula(vw_area ~ age + (1 + age | id)),
               regexp = "slope")
  # and sends the user to the general pipeline
  expect_error(unpack_fastlmm_formula(vw_area ~ age + (age | id)),
               regexp = "run_vw_lmm")
})


test_that("unpack_fastlmm_formula rejects crossed and nested groupings", {

  # Crossed: two separate bars
  expect_error(unpack_fastlmm_formula(vw_area ~ age + (1 | id) + (1 | site)),
               regexp = "2 random-effect terms|random-effect terms")

  # Nested. NOTE: lme4::findbars() expands `(1 | site/id)` into two bars,
  # `1 | id:site` and `1 | site`, so this is caught as a crossed model rather
  # than as a bad grouping expression. Either way it is refused.
  expect_error(unpack_fastlmm_formula(vw_area ~ age + (1 | site / id)),
               regexp = "random-effect terms")

  # An interaction grouping stays a single bar, with a non-symbol right side
  expect_error(unpack_fastlmm_formula(vw_area ~ age + (1 | site:id)),
               regexp = "single variable")
})


# ==============================================================================
# sum_rows_by_group
# ==============================================================================

test_that("sum_rows_by_group sums rows within groups, in group order", {

  X <- cbind(c(1, 2, 3, 4, 5), c(10, 20, 30, 40, 50))
  g <- c(1L, 2L, 1L, 3L, 2L)

  got <- verywise:::sum_rows_by_group(X, g, 3L)

  expect_equal(dim(got), c(3L, 2L))
  # group 1 = rows 1,3 | group 2 = rows 2,5 | group 3 = row 4
  expect_equal(got[, 1], c(4, 7, 4))
  expect_equal(got[, 2], c(40, 70, 40))
  expect_null(dimnames(got))
})


test_that("sum_rows_by_group orders by group number, not by label text", {

  # With >= 10 groups, character sorting would give 1, 10, 11, 2, ...
  # Row k must correspond to group k regardless.
  X <- matrix(seq_len(12), ncol = 1L)
  g <- c(1L, 10L, 11L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 12L)

  got <- verywise:::sum_rows_by_group(X, g, 12L)

  # group k holds exactly the value at the position where g == k
  for (k in 1:12) expect_equal(got[k, 1], X[which(g == k), 1], info = k)
})


test_that("sum_rows_by_group errors on a non-contiguous group index", {
  X <- matrix(1:4, ncol = 1L)
  expect_error(verywise:::sum_rows_by_group(X, c(1L, 1L, 3L, 3L), 3L),
               regexp = "not contiguous")
})


# ==============================================================================
# precompile_fastlmm
# ==============================================================================

# NOTE: the RNG *kind* is pinned, not just the seed. `prepare_session()`
# switches the session to "L'Ecuyer-CMRG" for reproducible parallel streams, and
# that is global: once any test has run a `run_*` pipeline, `set.seed(seed)`
# alone draws a different dataset here. Pinning makes these fixtures independent
# of which test files ran first.
make_long <- function(n_sub = 20, n_per = 3, seed = 1, tau = 0.8, sigma = 1) {
  withr::with_seed(seed, .rng_kind = "Mersenne-Twister", {
    id <- rep(seq_len(n_sub), each = n_per)
    n <- length(id)
    u <- rnorm(n_sub, 0, tau)
    data.frame(id = paste0("sub-", id),       # deliberately not 1..K integers
               age = rnorm(n),
               sex = rbinom(n, 1, 0.5),
               y = 1 + 0.4 * rnorm(n) + u[id] + rnorm(n, 0, sigma))
  })
}


test_that("precompile_fastlmm builds the design and the variance profile", {

  dat <- make_long()
  tmpl <- precompile_fastlmm(y ~ age + sex + (1 | id), list(dat), verbose = FALSE)

  expect_s3_class(tmpl, "vw_fastlmm_template")
  expect_equal(tmpl$terms, c("(Intercept)", "age", "sex"))
  expect_equal(tmpl$n_terms, 3L)
  expect_equal(tmpl$n_obs, nrow(dat))
  expect_equal(tmpl$n_groups, 20L)
  expect_equal(tmpl$df, nrow(dat) - 3L)        # REML
  expect_true(all(tmpl$n_per_group == 3L))

  # The grouping is recoded to a contiguous 1..K index, whatever the labels were
  expect_setequal(tmpl$group, seq_len(20L))
  expect_equal(length(tmpl$group_levels), 20L)

  # G holds the group sums of the design rows
  G <- tmpl$fits[[1]]$G
  expect_equal(dim(G), c(3L, 20L))
  expect_equal(G[1, ], tmpl$n_per_group)       # intercept column sums = n_k

  # One profile entry per usable lambda
  expect_gt(tmpl$n_lambda, 10L)
  expect_true(all(vapply(tmpl$fits[[1]]$lambda_prof,
                         function(lp) !is.null(lp$R), logical(1))))
})


test_that("precompile_fastlmm uses n_obs for df under ML", {
  dat <- make_long()
  tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), REML = FALSE,
                             verbose = FALSE)
  expect_equal(tmpl$df, nrow(dat))
})


test_that("precompile_fastlmm rejects degenerate groupings", {

  dat <- make_long()

  # A single group gives nothing to vary
  one <- dat; one$id <- "only"
  expect_error(precompile_fastlmm(y ~ age + (1 | id), list(one), verbose = FALSE),
               regexp = "only .*1.* level|at least 2 groups")

  # Missing grouping variable
  expect_error(precompile_fastlmm(y ~ age + (1 | nope), list(dat), verbose = FALSE),
               regexp = "not in the phenotype data")
})


test_that("precompile_fastlmm warns when every group has one observation", {
  dat <- make_long(n_sub = 20, n_per = 1)
  expect_message(precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = TRUE),
                 regexp = "one observation per group")
})


test_that("precompile_fastlmm requires a consistent grouping across imputations", {

  a <- make_long()
  b <- a
  b$id <- sample(b$id)   # same labels, different assignment

  expect_error(precompile_fastlmm(y ~ age + (1 | id), list(a, b), verbose = FALSE),
               regexp = "differs across")
})


test_that("precompile_fastlmm rejects a rank-deficient design", {
  dat <- make_long()
  dat$dup <- dat$age
  expect_error(precompile_fastlmm(y ~ age + dup + (1 | id), list(dat),
                                  verbose = FALSE),
               regexp = "rank deficient")
})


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
  expect_lt(max(abs(got$coef[, 1] - ref_fe[, "Estimate"]) / ref_fe[, "Std. Error"]),
            0.02)
  expect_lt(max(abs(got$se[, 1] - ref_fe[, "Std. Error"]) / ref_fe[, "Std. Error"]),
            0.01)

  # Variance components, within the grid refinement's resolution
  vc <- as.data.frame(lme4::VarCorr(ref))
  expect_equal(got$mfit[4, 1], vc$vcov[vc$grp == "id"], tolerance = 0.02)
  expect_equal(got$mfit[3, 1], vc$vcov[vc$grp == "Residual"], tolerance = 0.02)

  # ICC is derived from lambda, so it must be internally consistent
  expect_equal(got$mfit[2, 1],
               got$mfit[1, 1] / (1 + got$mfit[1, 1]))

  # Conditional residuals
  expect_lt(max(abs(got$resid[, 1] - stats::resid(ref))), 0.05)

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
  dat$y <- dat$age * 0.5 + rnorm(n)        # no `u` term at all

  ref <- lme4::lmer(y ~ age + (1 | id), data = dat, REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(ref))

  tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = FALSE)
  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  expect_equal(got$mfit[4, 1], vc$vcov[vc$grp == "id"], tolerance = 0.05)
  expect_equal(got$mfit[3, 1], vc$vcov[vc$grp == "Residual"], tolerance = 0.01)

  # Follows the mixed fit, not the least-squares one
  expect_equal(as.numeric(got$coef[, 1]), as.numeric(lme4::fixef(ref)),
               tolerance = 1e-3)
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
    d$y <- d$age * 0.5 + rnorm(n)          # null: no random intercept
    tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(d), verbose = FALSE)
    if (fit_chunk_fastlmm(cbind(d$y), tmpl)$mfit[4, 1] == 0) hit_zero <- hit_zero + 1L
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

  tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = FALSE,
                             lambda_search = list(grid = 0,
                                                  n_refine_rounds = 0L))
  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  ols <- stats::lm(y ~ age, data = dat)

  expect_equal(as.numeric(got$coef[, 1]), as.numeric(coef(ols)), tolerance = 1e-10)
  expect_equal(as.numeric(got$se[, 1]),
               as.numeric(summary(ols)$coefficients[, 2]), tolerance = 1e-10)
  # and the residuals are then the plain OLS residuals
  expect_equal(as.numeric(got$resid[, 1]), as.numeric(resid(ols)),
               tolerance = 1e-10)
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
    regexp = "one observation per group")

  got <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  ols <- stats::lm(y ~ age, data = dat)
  expect_equal(as.numeric(got$coef[, 1]), as.numeric(coef(ols)),
               tolerance = 1e-8)
})


test_that("refinement increases the profile likelihood it maximises", {

  # What the refinement guarantees is that it finds a *higher* profile
  # likelihood than the grid alone: `take_better()` only ever accepts a strict
  # improvement, so this is monotone by construction.
  #
  # It does NOT guarantee that every round moves tau^2 closer to lme4's
  # estimate. Those usually coincide, but tau^2 = lambda * Q/df and lme4
  # parametrises the variance differently, so a lambda nearer *our* optimum can
  # sit marginally further from lme4's tau^2. Asserting the latter made this
  # test depend on the particular dataset.
  dat <- make_long(n_sub = 40, n_per = 3, seed = 11)

  X <- stats::model.matrix(~ age + sex, dat)
  p <- ncol(X)
  grp <- match(dat$id, unique(dat$id))
  K <- length(unique(grp))
  n_per_group <- tabulate(grp, K)
  G <- t(rowsum(X, grp))
  Y <- cbind(dat$y)

  prof <- Filter(Negate(is.null), lapply(check_lambda_grid(NULL), function(l) {
    verywise:::compute_lambda_profile(l, XtX = crossprod(X), G = G,
                                       n_per_group = n_per_group)
  }))

  ll <- vapply(0:3, function(r) {
    verywise:::search_lambda(
      XtY = crossprod(X, Y), S = rowsum(Y, grp), YtY = colSums(Y * Y),
      lambda_prof = prof, XtX = crossprod(X), G = G,
      n_per_group = n_per_group, REML = TRUE, df = nrow(X) - p,
      n_refine_rounds = r)$logLL[1]
  }, numeric(1))

  # Never worse than the grid, and strictly better by the time it has had a
  # couple of rounds to narrow the bracket
  expect_true(all(diff(ll) >= 0))
  expect_gt(ll[3], ll[1])
})


test_that("the refined variance components land close to lme4", {

  skip_if_not_installed("lme4")

  # The absolute claim that matters: whatever route it takes, the default
  # settings must agree with `lme4` well inside the sampling uncertainty of a
  # variance component (which is of order sqrt(2/K), i.e. ~22% at K = 40).
  dat <- make_long(n_sub = 40, n_per = 3, seed = 11)
  fml <- y ~ age + sex + (1 | id)

  ref <- lme4::lmer(fml, data = dat, REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(ref))

  got <- fit_chunk_fastlmm(cbind(dat$y),
                       precompile_fastlmm(fml, list(dat), verbose = FALSE))

  expect_equal(got$mfit[4, 1], vc$vcov[vc$grp == "id"], tolerance = 0.02)
  expect_equal(got$mfit[3, 1], vc$vcov[vc$grp == "Residual"], tolerance = 0.02)

  # ... and turning the refinement off must be no better, so it is demonstrably
  # doing something
  raw <- fit_chunk_fastlmm(cbind(dat$y),
                       precompile_fastlmm(fml, list(dat), verbose = FALSE,
                                          lambda_search = list(n_refine_rounds = 0L)))
  ref_tau2 <- vc$vcov[vc$grp == "id"]
  expect_lte(abs(got$mfit[4, 1] - ref_tau2), abs(raw$mfit[4, 1] - ref_tau2))
})


test_that("fit_chunk_fastlmm pools multiple imputed datasets", {

  a <- make_long(n_sub = 30, n_per = 3, seed = 5)
  b <- a; b$age <- b$age + rnorm(nrow(b), 0, 0.05)
  c_ <- a; c_$age <- c_$age + rnorm(nrow(c_), 0, 0.05)

  tmpl <- precompile_fastlmm(y ~ age + sex + (1 | id), list(a, b, c_),
                             verbose = FALSE)
  expect_equal(tmpl$m, 3L)

  got <- fit_chunk_fastlmm(cbind(a$y, a$y), tmpl)

  expect_equal(dim(got$coef), c(3L, 2L))
  expect_true(all(is.finite(got$coef)))

  # Pooling across imputations inflates the SE relative to any single one
  single <- fit_chunk_fastlmm(cbind(a$y), precompile_fastlmm(
    y ~ age + sex + (1 | id), list(a), verbose = FALSE))
  expect_gte(got$se[2, 1], single$se[2, 1] * 0.99)
})


# ==============================================================================
# lambda_search_control
# ==============================================================================

test_that("lambda_search_control defaults are the documented grid", {

  ctl <- lambda_search_control()

  expect_s3_class(ctl, "lambda_search_control")
  expect_named(ctl, c("grid", "n_refine", "n_refine_rounds"))

  # Zero plus 40 log-spaced values spanning 1e-6 to 1e2
  expect_length(ctl$grid, 41)
  expect_equal(min(ctl$grid), 0)
  expect_equal(max(ctl$grid), 100)

  expect_identical(ctl$n_refine, 8L)
  expect_identical(ctl$n_refine_rounds, 2L)

  # The default is written once, in the signature: `check_lambda_grid(NULL)`
  # must resolve to the very same thing rather than keeping its own copy
  expect_identical(check_lambda_grid(NULL), ctl$grid)
})


test_that("lambda_search_control sorts, de-duplicates and validates the grid", {

  expect_equal(lambda_search_control(grid = c(2, 0, 1, 2))$grid, c(0, 1, 2))

  expect_error(lambda_search_control(grid = c(0, -1)), "non-negative")
  expect_error(lambda_search_control(grid = c(0, NA)), "non-negative")
  expect_error(lambda_search_control(grid = numeric(0)), "non-negative")

  expect_error(lambda_search_control(n_refine = -1))
  expect_error(lambda_search_control(n_refine_rounds = 2.5))
})


test_that("check_lambda_search accepts an object, a partial list, or NULL", {

  default <- lambda_search_control()

  expect_identical(check_lambda_search(NULL), default)
  expect_identical(check_lambda_search(default), default)

  # A partial list is completed with the defaults, not left incomplete
  got <- check_lambda_search(list(n_refine_rounds = 0L))
  expect_s3_class(got, "lambda_search_control")
  expect_identical(got$n_refine_rounds, 0L)
  expect_identical(got$n_refine, default$n_refine)
  expect_identical(got$grid, default$grid)
})


test_that("check_lambda_search rejects typos rather than ignoring them", {

  # Silently dropping an unknown name would leave the default in place while
  # the run looked like it had honoured the request
  expect_error(check_lambda_search(list(n_refine_round = 0L)),
               "Unknown")
  expect_error(check_lambda_search(list(0L)), "must be named")
  # See the note in test-tfce_helpers.R: match text that cannot be split by
  # `cli`'s line wrapping
  expect_error(check_lambda_search(c(0, 1, 2)), "lambda_search_control")
})


test_that("the lambda_search summary records the settings compactly", {

  smry <- verywise:::summarize_lambda_search(
    lambda_search_control(grid = c(0, 1, 2), n_refine_rounds = 0L))

  expect_equal(smry$n_grid, 3)
  expect_equal(smry$grid_range, c(0, 2))
  expect_equal(smry$n_refine_rounds, 0L)
})


test_that("print.lambda_search_control says whether it refines", {

  # `cli` writes to the message stream, not stdout
  expect_message(print(lambda_search_control()), "81")
  expect_message(print(lambda_search_control(n_refine_rounds = 0)),
                 "No refinement")
})
