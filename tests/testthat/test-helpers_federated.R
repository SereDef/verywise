test_that("compute_site_moments returns X'Y and the sums of Y and Y^2", {
  withr::local_seed(1)
  X <- cbind(1, rnorm(6))
  Y <- matrix(rnorm(18), 6, 3)

  m <- compute_site_moments(X, Y)

  expect_equal(m$XtY, t(X) %*% Y)
  expect_equal(unname(m$psumsY), rbind(colSums(Y), colSums(Y^2)))
})
