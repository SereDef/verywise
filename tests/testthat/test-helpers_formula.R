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
  expect_match(deparse(got$formula), "age \\* sex")
})

test_that("unpack_fastlmm_formula rejects a model with no random effect", {
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + sex)
  )
  # ... and points at the single-level pipeline
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age)
  )
})

test_that("unpack_fastlmm_formula rejects random slopes", {
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + (age | id))
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + (1 + age | id))
  )
  # and sends the user to the general pipeline
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + (age | id))
  )
})

test_that("unpack_fastlmm_formula rejects crossed and nested groupings", {
  # Crossed: two separate bars
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + (1 | id) + (1 | site))
  )

  # Nested. NOTE: lme4::findbars() expands `(1 | site/id)` into two bars,
  # `1 | id:site` and `1 | site`, so this is caught as a crossed model rather
  # than as a bad grouping expression. Either way it is refused.
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + (1 | site / id))
  )

  # An interaction grouping stays a single bar, with a non-symbol right side
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    unpack_fastlmm_formula(vw_area ~ age + (1 | site:id))
  )
})

# Brain as exposure (e.g. `bmi ~ vw_thickness + age`) in the single-level
# pipeline: the closed-form Frisch-Waugh-Lovell solution is checked against
# literal per-vertex `stats::lm()` fits (no FreeSurfer / brain data needed).

# ==============================================================================
test_that("the brain can be found on either side of the formula", {
  expect_equal(get_brain_role(vw_thickness ~ age)$role, "outcome")

  b <- get_brain_role(bmi ~ vw_area * sex + age)
  expect_equal(b$role, "exposure")
  expect_equal(b$var, "vw_area")
  expect_equal(b$outcome, "bmi")

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    get_brain_role(vw_area ~ vw_thickness + age)
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    get_brain_role(bmi ~ vw_area + vw_thickness)
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    get_brain_role(bmi + age ~ vw_area)
  )
})

test_that("unpack_formula includes the brain terms", {
  d <- make_bx_data()$pheno
  expect_identical(
    unpack_formula(bmi ~ age + vw_thickness * sex, d),
    c("(Intercept)", "age", "vw_thickness", "sexM", "vw_thickness:sexM")
  )
})

# ── unpack_formula ────────────────────────────────────────────────────────────

test_that("unpack_formula returns fixed-effect term names for LME formula", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)

  terms_out <- unpack_formula(test_formula, pheno)

  expect_type(terms_out, "character")
  # Should include intercept and fixed predictors, but NOT random-effects bar
  expect_in("(Intercept)", terms_out)
  expect_all_false(grepl("\\|", terms_out))
})

test_that("unpack_formula returns design matrix when return_X = TRUE", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  n_obs <- nrow(pheno)
  test_formula <- vw_area ~ sex + age + wisdom + (1 | id)

  X <- unpack_formula(test_formula, pheno, return_X = TRUE)

  expect_true(is.matrix(X))
  expect_equal(nrow(X), n_obs)
  expect_in("(Intercept)", colnames(X))
})

test_that("unpack_formula works for plain lm formula without random terms", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))

  lm_formula <- vw_area ~ sex + age + wisdom

  terms_out <- unpack_formula(lm_formula, pheno)

  expect_type(terms_out, "character")
  expect_in("(Intercept)", terms_out)
})
