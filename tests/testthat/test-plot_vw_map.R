# Plotting tests require a stable local Python/nilearn/FreeSurfer setup
# ── Fixtures ──────────────────────────────────────────────────────────────────
# ── Input validation & File Resolution ────────────────────────────────────────

test_that("errors if res_dir does not exist", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  expect_snapshot(
    plot_vw_map("/nonexistent/path", term = "age"),
    error = TRUE
  )
})

test_that("errors if term is absent from stack_names.txt", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")

  expect_snapshot(
    plot_vw_map(res_dir, term = "__no_such_term__"),
    error = TRUE
  )
})

test_that("errors when coef file is missing for requested hemisphere", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")

  dir <- withr::local_tempdir()
  file.copy(file.path(res_dir, "stack_names.txt"), dir)
  
  expect_snapshot(
    plot_vw_map(dir, term = "age", hemi = "lh", threshold = NULL),
    error = TRUE,
    transform = function(x) gsub(dir, "<TEMP_DIR>", x, fixed = TRUE)
  )
})

test_that("warns and continues when stack_names.txt is missing (meta-analysis mode)", {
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

  expect_file_exists(res)
})

# ── End-to-end Orchestration ──────────────────────────────────────────────────

test_that("successfully generates an interactive plot with CWS masking", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")

  # This tests the default threshold = 'cws' routing without mocking
  res <- plot_vw_map(
    res_dir = res_dir, 
    term = "age", 
    hemi = "lh",
    fs_template = "fsaverage5"
  )
  
  expect_file_exists(res)
  expect_match(basename(res), "\\.html$")
})

test_that("successfully generates a static plot with numeric thresholding", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")

  tmp_png <- withr::local_tempfile(fileext = ".png")
  
  res <- plot_vw_map(
    res_dir = res_dir, 
    term = "age", 
    hemi = "both", 
    threshold = 0.05,
    to_file = tmp_png,
    cmap = "viridis",
    dpi = 50L
  )
  
  expect_file_exists(res)
  expect_match(basename(res), "\\.png$")
  expect_gt(file.size(res), 0)
})

