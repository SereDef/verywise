test_that("with_seed() is reproducible and restores the caller's RNG state", {
  set.seed(1)
  before <- .Random.seed

  a <- with_seed(42, stats::runif(3))
  b <- with_seed(42, stats::runif(3))

  expect_identical(a, b)
  expect_identical(.Random.seed, before)
})

test_that("ensure_dir creates or checks path correctly", {
  tmp <- file.path(withr::local_tempdir(), "nonexistent_subdir")

  # ensure_dir errors if directory does not exist
  expect_snapshot(error = TRUE, transform = scrub_snapshot, ensure_dir(tmp))

  tmp2 <- file.path(withr::local_tempdir(), "should_be_created")
  expect_no_file(tmp2)
  
  # ensure_dir warns and creates the directory when create_if_not = TRUE
  expect_no_error(ensure_dir(tmp2, create_if_not = TRUE))
  expect_dir_exists(tmp2)

  tmp3 <- withr::local_tempdir()
  result <- ensure_dir(tmp3)
  expect_equal(result, tmp3)

  outp_dir <- NULL
  result_default <- ensure_dir(outp_dir)
  expect_dir_exists(result_default)
  expect_match(result_default, "verywise_results$")
  unlink(result_default, recursive = TRUE)  # cleanup

})

