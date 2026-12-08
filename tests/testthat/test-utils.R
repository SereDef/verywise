test_that("with_seed() is reproducible and restores the caller's RNG state", {
  set.seed(1)
  before <- .Random.seed

  a <- with_seed(42, stats::runif(3))
  b <- with_seed(42, stats::runif(3))

  expect_identical(a, b)
  expect_identical(.Random.seed, before)
})
