
library(metafor)

# Example data
set.seed(3108)

# `fixtures/fs7/results` is the *input*: the per-study results being combined.
# The output goes to a temp dir so that running the suite leaves the repo clean.
res_dir <- test_path("fixtures", "fs7", "results")
out_dir <- withr::local_tempdir(.local_envir = teardown_env())

test_that("run_vw_meta runs end-to-end with FDR correction", {

  # I meta-analyse two terms from the same model, which makes no sense but 
  # only for the pipeline to run 

  result <- run_vw_meta(
      term = c("age", "wisdom"), 
      hemi = "lh", 
      measure = "area",
      study_names = c("S1", "S2"),
      study_weights = NULL,
      res_dirs = c(res_dir, res_dir), 
      outp_dir = out_dir,
      mtc = 'fdr',
      fs_template = "fsaverage",
      n_cores = 1, 
      verbose = TRUE
    )
  
  # Structure tests
  expect_type(result, "list")
  expect_named(result, c("coef", "se", "p"))
  expect_s4_class(result$coef, "FBM")
  expect_s4_class(result$se, "FBM")
  expect_s4_class(result$p, "FBM")

  expect_true(file.exists(
    file.path(out_dir, 'lh.area.age.coef.mgh')))
  expect_true(file.exists(
    file.path(out_dir, 'lh.area.age.p.mgh')))
  expect_true(file.exists(
    file.path(out_dir, 'lh.area.age.fdr.mgh')))
  
})


test_that("run_vw_meta runs end-to-end with MCZ correction", {

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_meta(
      term = c("age", "wisdom"), 
      hemi = "lh", 
      measure = "area",
      study_names = c("S1", "S2"),
      study_weights = NULL,
      res_dirs = c(res_dir, res_dir), 
      outp_dir = out_dir,
      mtc = 'mcz',
      FS_HOME = fs_home,
      fs_template = "fsaverage",
      n_cores = 1, 
      verbose = TRUE
    )
  
  # Structure tests
  expect_type(result, "list")
  # Cluster-wise correction adds its own container. NOTE: this used to be
  # absent, because the averaged input smoothness (0.49) was never clamped into
  # the range FreeSurfer ships simulation tables for, so `compute_clusters()`
  # always bailed out and the mcz path silently did nothing here.
  expect_named(result, c("coef", "se", "p", "mcz_clust"))
  expect_s4_class(result$coef, "FBM")
  expect_s4_class(result$se, "FBM")
  expect_s4_class(result$p, "FBM")
  expect_s4_class(result$mcz_clust, "FBM")

  # A meta-analysis estimates a single term, which `result_path` already names,
  # so the maps carry no `.stack<i>.` infix
  expect_true(file.exists(
    file.path(out_dir, 'lh.area.age.coef.mgh')))
  expect_true(file.exists(
    file.path(out_dir, 'lh.area.age.p.mgh')))

  # The cluster backing file is a deliverable here, so it is kept
  expect_true(file.exists(
    file.path(out_dir, 'lh.area.age.mcz_clust.bk')))

  # Cluster numbers are 0 (not in a cluster) or a positive label, never NA
  clust <- result$mcz_clust[1, ]
  expect_false(anyNA(clust))
  expect_true(all(clust >= 0))
})