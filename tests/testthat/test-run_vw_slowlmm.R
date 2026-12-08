test_that("run_vw_slowlmm matches run_vw_lmm on the same data", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  run <- function(fun, env = parent.frame()) {
    fun(
      formula = vw_area ~ sex + age + (1 | id),
      pheno = fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(.local_envir = env),
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "fdr",
      FS_HOME = "",
      n_cores = 1,
      verbose = FALSE
    )
  }

  slow <- suppressWarnings(run(run_vw_slowlmm))
  fast <- suppressWarnings(run(run_vw_lmm))

  expect_contains(names(slow), c("coef", "se", "p", "mfit", "resid"))
  fitted <- which(!is.na(fast$coef[1, ]))
  expect_gt(length(fitted), 0)
  expect_equal(slow$coef[, fitted], fast$coef[, fitted], tolerance = 1e-4)
  expect_equal(slow$se[, fitted], fast$se[, fitted], tolerance = 1e-3)
})

test_that("run_vw_slowlmm rejects a formula without random effects", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_slowlmm(
      formula = vw_area ~ sex + age,
      pheno = fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(),
      fs_template = "fsaverage3",
      verbose = FALSE
    )
  )
})
