# Extracted from test-plot_vw_map.R:63

# test -------------------------------------------------------------------------
skip_on_ci()
skip_if_not_installed("reticulate")
skip_if_no_freesurfer()
subj_dir <- test_path("fixtures", "fs7")
res_dir <- file.path(subj_dir, "results")
dir <- withr::local_tempdir()
file.copy(
  file.path(res_dir, "lh.area.stack3.coef.mgh"),
  file.path(dir, "lh.area.age.coef.mgh")
)
expect_snapshot(
  res <- plot_vw_map(dir, term = "age", hemi = "lh", threshold = NULL),
  transform = function(x) gsub(dir, "<TEMP_DIR>", x, fixed = TRUE)
)
