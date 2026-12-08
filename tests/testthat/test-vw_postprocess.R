library(bigstatsr)

set.seed(42)

# Create small example FBMs
n_verts <- 10
n_terms <- 3
n_obsvt <- 10
mat_type <- "float"

coefs <- c(1.5, 2.5, 0.00000001)
ses <- c(0.2, 0.01, 2)
ps <- c(1, 0.00001, 0.00000000000000000000001)
resids <- rnorm(n_obsvt)

logps <- -1 * log10(ps)

vw_results <- list(
  coef = FBM(nrow=n_terms, ncol=n_verts, type=mat_type, init = rep(coefs, n_verts)),
    se = FBM(nrow=n_terms, ncol=n_verts, type=mat_type, init = rep(ses, n_verts)),
     p = FBM(nrow=n_terms, ncol=n_verts, type=mat_type, init = rep(ps, n_verts)),
 resid = FBM(nrow=n_obsvt, ncol=n_verts, type=mat_type, init = rep(resids, n_verts))
)

test_that("convert_to_mgh writes correct output for basic stats", {

  tmpdir <- withr::local_tempdir()
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)

  result_path <- file.path(tmpdir, "stats/hemi.measure")

  # Mock fbm2mgh to capture calls instead of writing .mgh
  called <- list()
  mock_fbm2mgh <- function(fbm, fnames, mode) {
    called <<- append(called, list(list(fnames = fnames, mode = mode, data = fbm[])))
    invisible(NULL)
  }

  # Run with mock
  with_mocked_bindings(
    fbm2mgh = mock_fbm2mgh,
    convert_to_mgh(vw_results, result_path, fixed_terms = 1:n_terms)
  )

  # Check that residuals use correct mode
  resid_call <- called[[which(vapply(called, function(x) any(
    grepl("residuals.mgh", x$fnames)), logical(1)))]]
  expect_equal(resid_call$mode, "allrows.1file")

  # Check that coef and se are untransformed
  coef_call <- called[[which(vapply(called, function(x) any(
    grepl("coef", x$fnames)), logical(1)))]]
  expected <- matrix(rep(coefs, n_verts), nrow = n_terms)
  expect_equal(coef_call$data, expected)

  # Check that -log10p transformation works
  log10p_call <- called[[which(vapply(called, function(x) any(
    grepl("-log10p", x$fnames)), logical(1)))]]
  expected <- matrix(rep(logps, n_verts), nrow = n_terms)
  expect_equal(log10p_call$data, expected, tolerance = 1e-10)
})

# ==============================================================================

test_that("convert_to_mgh applies FDR correction per term, not pooled", {

  withr::local_options(bigstatsr.downcast.warning = FALSE)

  n_v <- 500
  n_t <- 3

  # Term 1 is a "nuisance" term that is hugely significant everywhere (think
  # intercept or scanner), terms 2 and 3 are null-ish. Pooling the three into
  # a single BH ranking lets term 1 drag terms 2 and 3 down to significance.
  set.seed(1)
  pmat <- rbind(rep(1e-300, n_v),
                seq(0.001, 1, length.out = n_v),
                seq(0.002, 1, length.out = n_v))

  p_fbm <- FBM(nrow = n_t, ncol = n_v, type = "float")
  p_fbm[] <- pmat

  tmpdir <- withr::local_tempdir()
  result_path <- file.path(tmpdir, "lh.thickness")

  called <- list()
  mock_fbm2mgh <- function(fbm, fnames, mode) {
    called <<- append(called, list(list(fnames = fnames, data = fbm[])))
    invisible(NULL)
  }

  with_mocked_bindings(
    fbm2mgh = mock_fbm2mgh,
    convert_to_mgh(list(p = p_fbm), result_path, fixed_terms = 1:n_t,
                   stat_names = "fdr", verbose = FALSE)
  )

  fdr <- called[[which(vapply(called, function(x) any(
    grepl("fdr", x$fnames)), logical(1)))]]$data

  # Each row must equal BH applied to that row alone
  expected <- t(apply(pmat, 1, stats::p.adjust, method = "BH"))
  expect_equal(fdr, expected, tolerance = 1e-6)

  # Every row's q-values must be >= its raw p-values. This is the invariant
  # that pooling breaks: BH can only ever shrink significance within a term.
  expect_true(all(fdr >= pmat - 1e-6))

  # And the null-ish terms must not be rescued by term 1
  expect_true(min(fdr[2, ]) > 0.05)
  expect_true(min(fdr[3, ]) > 0.05)
})

# ==============================================================================

test_that("move_result_files correctly matches and copies files", {
  # Create temporary from/to directories
  from_dir <- file.path(tempdir(), "from_test")
  dir.create(from_dir, recursive = TRUE, showWarnings = FALSE)

  to_dir   <- file.path(tempdir(), "to_test")
  dir.create(to_dir, recursive = TRUE, showWarnings = FALSE)

  # Create mock file structure in from_dir
  files <- c(
    "lh.area.stack1.cache.th30.abs.sig.ocn.mgh", # matches clusters pattern
    "rh.volume.stack12.coef.mgh",                # matches coef pattern
    "stack_names.txt",                           # matches names file
    "random.txt"                                 # should not match
  )

  # Create them inside some sub-directories
  for (subdir in c('model1', 'model2')) {
    for (file in files) {
      dir.create(file.path(from_dir, subdir), recursive = TRUE, showWarnings = FALSE)
      writeLines("testdata", file.path(from_dir, subdir, file))
    }
  }

  # Run the function
  result <- move_result_files(from_dir, to_dir)

  # All matching files should have been copied
  expect_true(all(result))

  # Check that only matched files exist in to_dir
  copied_files <- list.files(to_dir, recursive = TRUE)
  expect_true(all(copied_files != "random.txt"))

  # Check that sub-directory structure is preserved
  expect_true(file.exists(file.path(to_dir, "model1", "stack_names.txt")))
  expect_true(file.exists(file.path(to_dir, "model2", "stack_names.txt")))

  expect_true(file.exists(file.path(to_dir, "model1", "lh.area.stack1.cache.th30.abs.sig.ocn.mgh")))
  expect_true(file.exists(file.path(to_dir, "model2", "rh.volume.stack12.coef.mgh")))

})

test_that("move_result_files returns invisible logical vector", {

  from_dir <- file.path(tempdir(), "from_empty_test")
  dir.create(from_dir, showWarnings = FALSE)

  to_dir   <- file.path(tempdir(), "to_empty_test")
  dir.create(to_dir, showWarnings = FALSE)

  ret <- move_result_files(from_dir, to_dir)
  expect_type(ret, "logical")
  expect_length(ret, 0)
})

test_that("convert_to_mgh hands the result backing files back instead of deleting them", {
  tmpdir <- withr::local_tempdir()
  result_path <- file.path(tmpdir, "lh.area")
  res <- list(
    coef = bigstatsr::FBM(2, 5, init = 1, backingfile = file.path(tmpdir, "lh.area.coef")),
    p = bigstatsr::FBM(2, 5, init = 0.5, backingfile = file.path(tmpdir, "lh.area.p"))
  )

  bk <- convert_to_mgh(res, result_path, fixed_terms = c("a", "b"),
                       stat_names = c("coef", "p", "-log10p", "fdr"),
                       verbose = FALSE)

  expect_setequal(bk, c(res$coef$backingfile, res$p$backingfile))
  expect_all_true(file.exists(bk))
  # The returned FBMs are still usable, e.g. by later parallel steps
  expect_equal(res$p[1, ], rep(0.5, 5), tolerance = 1e-6)
  # Scratch FBMs for the transformed p-values are removed straight away
  expect_length(list.files(tmpdir, pattern = "(log10p|fdr)\\.bk$"), 0)
  expect_true(file.exists(paste0(result_path, ".stack1.-log10p.mgh")))
})
