# ==============================================================================
# Which output file each `threshold` reads
#
# `load_and_mask_coef()` is pure file I/O: it needs no Python, no FreeSurfer and
# no fitted model, so these tests build a synthetic output directory rather than
# living in `test-plot_helpers.R` behind its reticulate/FreeSurfer skips.
# ==============================================================================

# A result directory holding one planted "significant" set per correction, each
# of a different size, so a mask can be traced back to the file it came from.
local_fake_result_dir <- function(n = 642, env = parent.frame()) {

  dir <- withr::local_tempdir(.local_envir = env)

  write_map <- function(what, values) {
    write_mgh(as_mgh(values),
             file.path(dir, paste("lh", "area", "stack1", what, "mgh",
                                  sep = ".")))
  }

  withr::local_seed(3108)

  # Significant vertices are always the first k, non-significant are safely
  # above any threshold used below
  sig <- function(k, value) c(rep(value, k), rep(0.9, n - k))

  write_map("coef", rnorm(n))
  write_map("p",       sig(3,  0.001))
  write_map("fdr",     sig(5,  0.01))
  write_map("tfce_p",  sig(7,  0.001))
  write_map("maxt_p",  sig(11, 0.01))

  # Cluster labels, as `mri_surfcluster --ocn` writes them: 0 outside, a
  # positive integer label inside
  write_mgh(as_mgh(c(rep(1L, 13), rep(0L, n - 13))),
           file.path(dir, "lh.area.stack1.cache.th30.abs.sig.ocn.mgh"))
  write_mgh(as_mgh(c(rep(1L, 17), rep(0L, n - 17))),
           file.path(dir, "lh.area.stack1.grf.th30.abs.sig.ocn.mgh"))

  dir
}


test_that("each threshold reads its own map", {

  dir <- local_fake_result_dir()

  mask_size <- function(threshold) {
    res <- load_and_mask_coef("lh", "area", "stack1", dir, threshold)
    expect_length(res$coef, 642)
    sum(res$mask)
  }

  expect_equal(mask_size("p < 0.01"),    3)
  expect_equal(mask_size("fdr < 0.05"),  5)
  expect_equal(mask_size("tfce < 0.05"), 7)
  expect_equal(mask_size("maxt < 0.05"), 11)
  expect_equal(mask_size("cws_mcz"),     13)
  expect_equal(mask_size("cws_rft"),     17)
})


test_that("the uncorrected p threshold does not pick up tfce_p or maxt_p", {

  # Both end in `p.mgh`, so the `P` pattern has to be anchored at the dot.
  # Without that, "p < 0.01" would match three files and silently use whichever
  # `list.files()` returned first.
  dir <- local_fake_result_dir()

  expect_silent(
    res <- load_and_mask_coef("lh", "area", "stack1", dir, "p < 0.01"))

  expect_equal(sum(res$mask), 3)
})


test_that("a tfce threshold with no permutation output falls back to no mask", {

  dir <- withr::local_tempdir()
  write_mgh(as_mgh(rnorm(642)), file.path(dir, "lh.area.stack1.coef.mgh"))

  expect_message(
    res <- load_and_mask_coef("lh", "area", "stack1", dir, "tfce < 0.05"),
    "No TFCE file found")

  expect_null(res$mask)
  expect_length(res$coef, 642)
})


test_that("an unrecognised threshold is reported, not silently ignored", {

  dir <- local_fake_result_dir()

  expect_message(
    res <- load_and_mask_coef("lh", "area", "stack1", dir, "wald < 0.05"),
    "Invalid threshold")

  expect_null(res$mask)
})
