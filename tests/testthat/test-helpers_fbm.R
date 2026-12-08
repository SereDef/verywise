test_that("flag_cols_with_zero flags columns containing zeros", {
  X <- bigstatsr::FBM(3, 4, init = 1)
  X[2, 2] <- 0
  X[3, 4] <- 0

  expect_equal(flag_cols_with_zero(X), c(FALSE, TRUE, FALSE, TRUE))
  # Rows and columns outside the masks are ignored
  expect_equal(
    flag_cols_with_zero(X, row.mask = c(1, 1, 0)),
    c(FALSE, TRUE, FALSE, FALSE)
  )
  expect_equal(
    flag_cols_with_zero(X, col.mask = c(TRUE, TRUE, FALSE, FALSE)),
    c(FALSE, TRUE)
  )
})

test_that("flag_cols_with_na flags columns with fewer than two estimates", {
  X <- bigstatsr::FBM(3, 3, init = NA_real_)
  X[1:2, 1] <- 1
  X[1, 2] <- 1

  expect_equal(flag_cols_with_na(X), c(FALSE, TRUE, TRUE))
})

test_that("flag_fbm_cols reports how many vertices it drops", {
  X <- bigstatsr::FBM(2, 4, init = 1)
  X[1, 1] <- 0
  expect_snapshot(flag_cols_with_zero(X, verbose = TRUE))
})

test_that("build_output_fbm initialises containers by type", {
  path <- file.path(withr::local_tempdir(), "lh.area")

  expect_equal(build_output_fbm(path, "p", 2, 3)[], matrix(1, 2, 3))
  expect_equal(build_output_fbm(path, "resid", 2, 3)[], matrix(0, 2, 3))
  expect_equal(build_output_fbm(path, "mcz_clust", 2, 3)[], matrix(0, 2, 3))
  expect_equal(build_output_fbm(path, "coef", 2, 3)[], matrix(NA_real_, 2, 3))
  expect_file_exists(paste0(path, c(".p.bk", ".resid.bk", ".coef.bk")))
})

test_that("build_output_fbm overwrites an existing backing file", {
  path <- file.path(withr::local_tempdir(), "lh.area")
  old <- build_output_fbm(path, "coef", 1, 2)
  old[] <- 5
  rm(old)

  new <- build_output_fbm(path, "coef", 3, 1)
  expect_equal(dim(new), c(3, 1))
  expect_all_true(is.na(new[]))
})

test_that("build_output_fbms creates the standard set of containers", {
  path <- file.path(withr::local_tempdir(), "lh.area")

  fbms <- build_output_fbms(
    path,
    n_terms = 3,
    n_verts = 10,
    n_resid = 5,
    n_fit_stats = 4
  )
  expect_named(fbms, c("coef", "se", "p", "mfit", "resid"))
  expect_equal(dim(fbms$coef), c(3, 10))
  expect_equal(dim(fbms$resid), c(5, 10))
  expect_equal(dim(fbms$mfit), c(4, 10))

  with_cov <- build_output_fbms(path, 3, 10, 5, 4, with_cov = TRUE)
  expect_equal(dim(with_cov$cov), c(1, 10))
})

test_that("build_output_fbm takes an explicit initial value", {
  path <- file.path(withr::local_tempdir(), "lh.area")
  expect_equal(build_output_fbm(path, "XtY", 2, 3, init = 0)[], matrix(0, 2, 3))
})

test_that("build_output_fbms can skip the residual container", {
  path <- file.path(withr::local_tempdir(), "lh.area")
  fbms <- build_output_fbms(path, 3, 10, n_resid = NULL, n_fit_stats = 5)
  expect_named(fbms, c("coef", "se", "p", "mfit"))
})
