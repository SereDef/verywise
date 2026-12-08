# ==============================================================================

test_that("move_result_files correctly matches and copies files", {
  # Create temporary from/to directories
  from_dir <- file.path(withr::local_tempdir(), "from_test")
  dir.create(from_dir, recursive = TRUE, showWarnings = FALSE)

  to_dir   <- file.path(withr::local_tempdir(), "to_test")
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
  expect_all_true(result)

  # Check that only matched files exist in to_dir
  copied_files <- list.files(to_dir, recursive = TRUE)
  expect_disjoint(basename(copied_files), "random.txt")

  # Check that sub-directory structure is preserved
  expect_file_exists(file.path(to_dir, "model1", "stack_names.txt"))
  expect_file_exists(file.path(to_dir, "model2", "stack_names.txt"))

  expect_file_exists(file.path(to_dir, "model1", "lh.area.stack1.cache.th30.abs.sig.ocn.mgh"))
  expect_file_exists(file.path(to_dir, "model2", "rh.volume.stack12.coef.mgh"))

})

test_that("move_result_files returns invisible logical vector", {
  from_dir <- file.path(withr::local_tempdir(), "from_empty_test")
  dir.create(from_dir, showWarnings = FALSE)

  to_dir   <- file.path(withr::local_tempdir(), "to_empty_test")
  dir.create(to_dir, showWarnings = FALSE)

  ret <- move_result_files(from_dir, to_dir)
  expect_type(ret, "logical")
  expect_length(ret, 0)
})

