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

  expect_snapshot(error = TRUE, transform = scrub_snapshot, lambda_search_control(grid = c(0, -1)))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, lambda_search_control(grid = c(0, NA)))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, lambda_search_control(grid = numeric(0)))

  expect_snapshot(error = TRUE, transform = scrub_snapshot, lambda_search_control(n_refine = -1))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, lambda_search_control(n_refine_rounds = 2.5))
})

test_that("print.lambda_search_control says whether it refines", {
  # `cli` writes to the message stream, not stdout
  expect_message(print(lambda_search_control()), "81")
  expect_message(print(lambda_search_control(n_refine_rounds = 0)),
                 "No refinement")
})

# ==============================================================================
# tfce_control
# ==============================================================================

test_that("tfce_control carries sensible defaults", {
  ctl <- tfce_control(terms = "age")

  expect_s3_class(ctl, "tfce_control")
  expect_equal(ctl$terms, "age")
  expect_equal(ctl$nperm, 1000L)
  expect_equal(ctl$tail, 2L)
  expect_equal(ctl$E, 1)
  expect_equal(ctl$H, 2)
  expect_equal(ctl$n_steps, 100L)
  expect_equal(ctl$p, 0.05)
})

test_that("tfce_control validates its arguments", {
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = 1))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = character(0)))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = NA_character_))

  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = "a", nperm = 0))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = "a", nperm = 10.5))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = "a", tail = 3))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = "a", n_steps = 1))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, tfce_control(terms = "a", p = 1.5))

  # Duplicated terms are collapsed
  expect_equal(tfce_control(terms = c("a", "a", "b"))$terms, c("a", "b"))
})

test_that("tfce_control warns when nperm cannot resolve p", {
  # 20 permutations cannot produce a p-value below 1/21 = 0.048, so a
  # threshold of 0.01 is unreachable
  expect_message(tfce_control(terms = "a", nperm = 20, p = 0.01),
                 regexp = "cannot resolve")

  # ... but the default pairing is fine
  expect_silent(tfce_control(terms = "a", nperm = 1000, p = 0.05))
})

