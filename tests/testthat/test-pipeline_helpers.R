# ==============================================================================
test_that("vw_describe_weights reports unweighted fits", {

  expect_equal(vw_describe_weights(NULL), "none")
  # `w` is ignored when no weights were requested
  expect_equal(vw_describe_weights(NULL, c(1, 2, 3)), "none")
})

# ==============================================================================
test_that("vw_describe_weights names the source of the weights", {

  # Column name
  expect_equal(vw_describe_weights("ipw"), "column 'ipw'")

  # Numeric vector, with correct pluralisation
  expect_equal(vw_describe_weights(c(1, 2, 3)), "numeric vector (3 values)")
  expect_equal(vw_describe_weights(2), "numeric vector (1 value)")
})

# ==============================================================================
test_that("vw_describe_weights summarizes the effective weights", {

  w <- c(0.5, 1, 2.5)

  expect_equal(vw_describe_weights("ipw", w),
               "column 'ipw', sum = 4, range = [0.5, 2.5]")

  expect_equal(vw_describe_weights(w, w),
               "numeric vector (3 values), sum = 4, range = [0.5, 2.5]")
})

# ==============================================================================
test_that("vw_describe_weights falls back to the source alone", {

  # No usable effective weights: report the source, but no (misleading) stats
  expect_equal(vw_describe_weights("ipw", NULL), "column 'ipw'")
  expect_equal(vw_describe_weights("ipw", numeric(0)), "column 'ipw'")
  expect_equal(vw_describe_weights("ipw", rep(NA_real_, 3)), "column 'ipw'")
  expect_equal(vw_describe_weights("ipw", c(Inf, NaN)), "column 'ipw'")
})
