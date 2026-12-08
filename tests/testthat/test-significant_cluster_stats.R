# Unit tests for the significant_cluster_stats function
test_that("significant_cluster_stats handles invalid directories", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_error(significant_cluster_stats("mean", "invalid_ss_dir", 
                                         file.path(subj_dir, 'results'), 
                                         "wisdom", "area", "lh"), 
               "Super-subject directory does not exist")
  
  expect_error(significant_cluster_stats("mean", file.path(subj_dir, 'ss'),
                                         "invalid_res_dir", "wisdom", "thickness", "rh"), 
               "Results directory does not exist")
})

test_that("We significant_cluster_stats with missing stack_names.txt", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(error = TRUE,
    significant_cluster_stats("mean", file.path(subj_dir, 'ss'),
                              file.path(subj_dir), "wisdom", "area", "lh"),
    transform = \(x) gsub(subj_dir, "<fs7>", x, fixed = TRUE))
})

test_that("significant_cluster_stats with invalid term", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(error = TRUE,
    significant_cluster_stats("mean", file.path(subj_dir, 'ss'),
                              file.path(subj_dir, 'results'),
                              "invalid_term", "thickness", "lh"))
})

test_that("significant_cluster_stats works when clusters are found", {
  subj_dir <- test_path("fixtures", "fs7")
  
  med_area = significant_cluster_stats(stat = 'median',
                            ss_dir = file.path(subj_dir, 'ss'),
                            res_dir = file.path(subj_dir, 'results'),
                            term='wisdom',
                            hemi='lh',
                            measure = 'area')
  
  expect_s3_class(med_area, "data.frame")
  expect_gt(nrow(med_area), 0)  # there's at least one row
  expect_gt(ncol(med_area), 1)  # there are multiple columns
})

test_that("significant_cluster_stats works when clusters are not found", {
  subj_dir <- test_path("fixtures", "fs7")
  
  med_area = significant_cluster_stats(stat = 'median',
                            ss_dir = file.path(subj_dir, 'ss'),
                            res_dir = file.path(subj_dir, 'results'),
                            term='sexMale',
                            hemi='lh',
                            measure = 'area')
  
  expect_null(med_area)  # No significant clusters should return NULL
})

test_that("significant_cluster_stats finds the cluster map of the requested mtc", {
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- withr::local_tempdir()
  file.copy(list.files(file.path(subj_dir, "results"), full.names = TRUE), res_dir)

  # No random field theory map yet
  expect_snapshot(error = TRUE,
    significant_cluster_stats("mean", file.path(subj_dir, "ss"), res_dir,
                              term = "wisdom", measure = "area", hemi = "lh",
                              mtc = "rft"),
    transform = \(x) gsub(res_dir, "<res_dir>", x, fixed = TRUE))

  # Rename the Monte Carlo maps as if they came from `mtc = "rft"`
  mcz_maps <- list.files(res_dir, pattern = "cache", full.names = TRUE)
  file.rename(mcz_maps, sub("cache", "grf", mcz_maps))

  from_rft <- significant_cluster_stats("mean", file.path(subj_dir, "ss"), res_dir,
                                        term = "wisdom", measure = "area",
                                        hemi = "lh", mtc = "rft")
  from_mcz <- significant_cluster_stats("mean", file.path(subj_dir, "ss"),
                                        file.path(subj_dir, "results"),
                                        term = "wisdom", measure = "area",
                                        hemi = "lh")
  expect_equal(from_rft, from_mcz)
})
