# ── load_and_mask_coef ────────────────────────────────────────────────────────

test_that("load_and_mask_coef warns and skips missing files", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")

  expect_snapshot(
    res <- load_and_mask_coef(
      "lh",
      "area",
      "stack999",
      res_dir,
      threshold = NULL
    )
  )
  expect_null(res$coef)
  expect_null(res$mask)
})

test_that("load_and_mask_coef handles numeric thresholds", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")
  lh_coef_file <- list.files(
    res_dir,
    pattern = "^lh\\..*\\.coef\\.mgh$",
    full.names = TRUE
  )[1]

  skip_if_not(file.exists(lh_coef_file), "Missing lh coef fixture")

  # We manually pull the stack ID from the file name to mock the call
  stack_id <- gsub(
    ".*\\.(stack[0-9]+)\\.coef\\.mgh",
    "\\1",
    basename(lh_coef_file)
  )

  res <- load_and_mask_coef("lh", "area", stack_id, res_dir, threshold = 0.5)
  expect_false(is.null(res$coef))
  expect_type(res$mask, "logical")
})

test_that("load_and_mask_coef applies CWS thresholds appropriately", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")
  lh_coef_file <- list.files(
    res_dir,
    pattern = "^lh\\..*\\.coef\\.mgh$",
    full.names = TRUE
  )[1]

  skip_if_not(file.exists(lh_coef_file), "Missing lh coef fixture")
  stack_id <- gsub(
    ".*\\.(stack[0-9]+)\\.coef\\.mgh",
    "\\1",
    basename(lh_coef_file)
  )

  # When threshold="cws" and OCN file exists, it applies mask.
  # If no OCN file exists, it will trigger a message and return unmasked.
  expect_snapshot({
    res <- load_and_mask_coef(
      "lh",
      "area",
      stack_id,
      res_dir,
      threshold = "cws"
    )
  })

  expect_false(is.null(res$coef))
})

# ── resolve_mesh ──────────────────────────────────────────────────────────────

test_that("resolve_mesh finds local FreeSurfer dir if it exists", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  # Mock a local FreeSurfer subjects directory
  mock_fs_home <- withr::local_tempdir()
  surf_dir <- file.path(mock_fs_home, "subjects", "fsaverage", "surf")
  dir.create(surf_dir, recursive = TRUE)

  scrub_tmp <- function(x) {
    gsub(paste0(mock_fs_home), "<FS_HOME>", x, fixed = TRUE)
  }

  expect_snapshot(
    {
      res <- resolve_mesh("fsaverage", mock_fs_home)
    },
    transform = scrub_tmp
  )

  expect_equal(res, mock_fs_home)
})

test_that("resolve_mesh returns NULL (Python download flag) if mesh is missing", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  mock_fs_home <- withr::local_tempdir()

  expect_snapshot({
    res <- resolve_mesh("fsaverage", mock_fs_home)
  })
  expect_null(res)
})

# ==============================================================================
# Which output file each `threshold` reads
#
# `load_and_mask_coef()` is pure file I/O: it needs no Python, no FreeSurfer and
# no fitted model, so these tests build a synthetic output directory rather than
# living in `test-plot_helpers.R` behind its reticulate/FreeSurfer skips.
# ==============================================================================

test_that("each threshold reads its own map", {
  dir <- local_fake_result_dir()

  mask_size <- function(threshold) {
    res <- load_and_mask_coef("lh", "area", "stack1", dir, threshold)
    expect_length(res$coef, 642)
    sum(res$mask)
  }

  expect_equal(mask_size("p < 0.01"), 3)
  expect_equal(mask_size("fdr < 0.05"), 5)
  expect_equal(mask_size("tfce < 0.05"), 7)
  expect_equal(mask_size("maxt < 0.05"), 11)
  expect_equal(mask_size("cws_mcz"), 13)
  expect_equal(mask_size("cws_rft"), 17)
})

test_that("the uncorrected p threshold does not pick up tfce.p or maxt.p", {
  # All three end in `.p.mgh`, so the `P` pattern has to be anchored right
  # after `stack<i>`. Without that, "p < 0.01" would match three files and
  # silently use whichever `list.files()` returned first.
  dir <- local_fake_result_dir()

  expect_silent(
    res <- load_and_mask_coef("lh", "area", "stack1", dir, "p < 0.01")
  )

  expect_equal(sum(res$mask), 3)
})

test_that("a tfce threshold with no permutation output falls back to no mask", {
  dir <- withr::local_tempdir()
  write_mgh(as_mgh(rnorm(642)), file.path(dir, "lh.area.stack1.coef.mgh"))

  expect_message(
    res <- load_and_mask_coef("lh", "area", "stack1", dir, "tfce < 0.05"),
    "No TFCE file found"
  )

  expect_null(res$mask)
  expect_length(res$coef, 642)
})

test_that("an unrecognised threshold is reported, not silently ignored", {
  dir <- local_fake_result_dir()

  expect_message(
    res <- load_and_mask_coef("lh", "area", "stack1", dir, "wald < 0.05"),
    "Invalid threshold"
  )

  expect_null(res$mask)
})
