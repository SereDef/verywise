# Unit tests for the extract_cluster_stats function
test_that("extract_cluster_stats handles invalid directories", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(error = TRUE, transform = scrub_snapshot, extract_cluster_stats("mean", "invalid_ss_dir", 
                                         file.path(subj_dir, 'results'), 
                                         "wisdom", "area", "lh"))
  
  expect_snapshot(error = TRUE, transform = scrub_snapshot, extract_cluster_stats("mean", file.path(subj_dir, 'ss'),
                                         "invalid_res_dir", "wisdom", "thickness", "rh"))
})

test_that("We extract_cluster_stats with missing stack_names.txt", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(error = TRUE,
    extract_cluster_stats("mean", file.path(subj_dir, 'ss'),
                              file.path(subj_dir), "wisdom", "area", "lh"),
    transform = \(x) gsub(subj_dir, "<fs7>", x, fixed = TRUE))
})

test_that("extract_cluster_stats with invalid term", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(error = TRUE,
    extract_cluster_stats("mean", file.path(subj_dir, 'ss'),
                              file.path(subj_dir, 'results'),
                              "invalid_term", "thickness", "lh"))
})

test_that("extract_cluster_stats works when clusters are found", {
  subj_dir <- test_path("fixtures", "fs7")
  
  med_area = extract_cluster_stats(stat = 'median',
                            ss_dir = file.path(subj_dir, 'ss'),
                            res_dir = file.path(subj_dir, 'results'),
                            term='wisdom',
                            hemi='lh',
                            measure = 'area')
  
  expect_s3_class(med_area, "data.frame")
  expect_gt(nrow(med_area), 0)  # there's at least one row
  expect_gt(ncol(med_area), 1)  # there are multiple columns
})

test_that("extract_cluster_stats works when clusters are not found", {
  subj_dir <- test_path("fixtures", "fs7")
  
  med_area = extract_cluster_stats(stat = 'median',
                            ss_dir = file.path(subj_dir, 'ss'),
                            res_dir = file.path(subj_dir, 'results'),
                            term='sexMale',
                            hemi='lh',
                            measure = 'area')
  
  expect_null(med_area)  # No significant clusters should return NULL
})

test_that("extract_cluster_stats finds the cluster map of the requested mtc", {
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- withr::local_tempdir()
  file.copy(list.files(file.path(subj_dir, "results"), full.names = TRUE), res_dir)

  # No random field theory map yet
  expect_snapshot(error = TRUE,
    extract_cluster_stats("mean", file.path(subj_dir, "ss"), res_dir,
                              term = "wisdom", measure = "area", hemi = "lh",
                              mtc = "rft"),
    transform = \(x) gsub(res_dir, "<res_dir>", x, fixed = TRUE))

  # Rename the Monte Carlo maps as if they came from `mtc = "rft"`
  mcz_maps <- list.files(res_dir, pattern = "cache", full.names = TRUE)
  file.rename(mcz_maps, sub("cache", "grf", mcz_maps))

  from_rft <- extract_cluster_stats("mean", file.path(subj_dir, "ss"), res_dir,
                                        term = "wisdom", measure = "area",
                                        hemi = "lh", mtc = "rft")
  from_mcz <- extract_cluster_stats("mean", file.path(subj_dir, "ss"),
                                        file.path(subj_dir, "results"),
                                        term = "wisdom", measure = "area",
                                        hemi = "lh")
  expect_equal(from_rft, from_mcz)
})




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

