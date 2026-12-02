# Example data
set.seed(3108)

subj_dir <- test_path("fixtures", "fs7")
pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))

test_formula <- vw_area ~ sex + age + wisdom

# ==============================================================================
test_that("run_vw_lm rejects mixed model formulas", {

  expect_error(
    run_vw_lm(
      formula = vw_area ~ sex + age + (1 | id),
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = withr::local_tempdir(),
      hemi = "lh",
      verbose = FALSE
    ),
    regexp = "random-effect"
  )
})

# ==============================================================================
test_that("run_vw_lm runs end-to-end with simulated data", {

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage",
    apply_cortical_mask = TRUE,
    folder_id = "folder_id",
    tolerate_surf_not_found = 20,
    weights = NULL,
    seed = 42,
    n_cores = 1,
    chunk_size = 1000,
    FS_HOME = fs_home,
    fwhm = 10,
    mcz_thr = 30,
    cwp_thr = 0.025,
    save_optional_cluster_info = FALSE,
    save_ss = FALSE,
    save_residuals = FALSE,
    verbose = TRUE
  )

  # Structure tests
  expect_type(result, "list")
  expect_named(result, c("coef", "se", "p", "mfit", "resid", "clust"))
  expect_s4_class(result$coef, "FBM")
  expect_s4_class(result$se, "FBM")
  expect_s4_class(result$p, "FBM")
  expect_s4_class(result$mfit, "FBM")
  expect_s4_class(result$resid, "FBM")
  expect_s4_class(result$clust, "FBM")

  # 4 terms (intercept, sexMale, age, wisdom) x all fsaverage vertices
  expect_equal(dim(result$coef), c(4, count_vertices("fsaverage")))
  # r2, r2adj, sigma, aic
  expect_equal(dim(result$mfit), c(4, count_vertices("fsaverage")))
  # one residual per observation
  expect_equal(nrow(result$resid), nrow(pheno))

  expect_true(file.exists(
    file.path(outp_dir, 'lh.area.stack1.coef.mgh')))
  expect_true(file.exists(
    file.path(outp_dir, 'lh.area.stack2.p.mgh')))
  expect_true(file.exists(
    file.path(outp_dir, 'lh.area.stack3.cache.th30.abs.sig.ocn.mgh')))

  # Model fit maps are named after the linear model statistics
  for (stat in c("r2", "r2adj", "sigma", "aic")) {
    expect_true(file.exists(file.path(outp_dir, paste0("lh.area.", stat, ".mgh"))))
  }
  # ... and NOT after the mixed model ones
  expect_false(file.exists(file.path(outp_dir, "lh.area.singular.mgh")))

  expect_true(file.exists(file.path(outp_dir, "lh.area.model.summary.yml")))
  expect_true(file.exists(file.path(outp_dir, "stack_names.txt")))

  # The summary describes the fit, including the (absence of) weights
  summ <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(summ$model_type, "linear model")
  expect_equal(summ$weights, "none")
  expect_equal(summ$pvalue_method, "t")
  expect_equal(summ$residual_df, nrow(pheno) - 4L)

  # Residuals should NOT be persisted to disk when save_residuals = FALSE
  expect_false(file.exists(result$resid$rds))

  mgh_resid_files <- list.files(outp_dir, pattern = "residuals\\.mgh$",
                                recursive = TRUE, full.names = TRUE)
  expect_length(mgh_resid_files, 0)
})

# ==============================================================================
test_that("run_vw_lm estimates match a vertex-by-vertex stats::lm", {

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    mtc = "fdr", # skip the (slow) FreeSurfer cluster correction here
    seed = 42,
    n_cores = 1,
    verbose = FALSE
  )

  # No cluster correction requested
  expect_false("clust" %in% names(result))
  expect_true(file.exists(file.path(outp_dir, "lh.area.stack1.coef.mgh")))

  # Rebuild the super-subject matrix to get the raw vertex data
  ss <- build_supersubject(
    subj_dir = subj_dir,
    folder_ids = pheno$folder_id,
    supsubj_dir = withr::local_tempdir(),
    measure = "area",
    hemi = "lh",
    fs_template = "fsaverage",
    n_cores = 1,
    save_rds = FALSE,
    verbose = FALSE
  )

  # Pick a few vertices that were actually modeled
  modeled <- which(!is.na(result$coef[1, ]))
  expect_gt(length(modeled), 0)

  set.seed(1)
  for (v in sample(modeled, 10)) {

    d <- pheno
    d$y <- ss[, v]
    fit <- stats::lm(y ~ sex + age + wisdom, data = d)
    smry <- summary(fit)$coefficients

    # Note: results are stored in single precision (float) FBMs
    expect_equal(result$coef[, v], unname(smry[, 1]), tolerance = 1e-5)
    expect_equal(result$se[, v], unname(smry[, 2]), tolerance = 1e-5)
    expect_equal(result$p[, v], unname(smry[, 4]), tolerance = 1e-5)

    expect_equal(result$mfit[1, v], summary(fit)$r.squared, tolerance = 1e-5)
    expect_equal(result$mfit[2, v], summary(fit)$adj.r.squared, tolerance = 1e-5)
    expect_equal(result$mfit[3, v], summary(fit)$sigma, tolerance = 1e-5)
    expect_equal(result$mfit[4, v], stats::AIC(fit), tolerance = 1e-5)

    expect_equal(result$resid[, v], unname(stats::residuals(fit)),
                 tolerance = 1e-5)
  }
})

# ==============================================================================
test_that("run_vw_lm gives the same results in parallel", {

  skip_on_os("linux") # System settings implicit parallelism
  fs_home <- skip_if_no_freesurfer()

  args <- list(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    hemi = "lh",
    mtc = "fdr",
    chunk_size = 500,
    seed = 42,
    verbose = FALSE
  )

  seq_res <- do.call(run_vw_lm,
    c(args, list(outp_dir = withr::local_tempdir(), n_cores = 1)))
  par_res <- do.call(run_vw_lm,
    c(args, list(outp_dir = withr::local_tempdir(), n_cores = 2)))

  expect_equal(seq_res$coef[], par_res$coef[])
  expect_equal(seq_res$se[], par_res$se[])
  expect_equal(seq_res$p[], par_res$p[])
  expect_equal(seq_res$mfit[], par_res$mfit[])
})

# ── save_cov: term covariance extraction through run_vw_lm() ─────────────────

test_that("run_vw_lm rejects save_cov with non-existent or wrong number of terms", {

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  expect_error(
    run_vw_lm(
      formula = test_formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      save_cov = "age", # only one term, should error before any modeling starts
      verbose = FALSE
    ),
    regexp = "Only one covariance can be extracted"
  )

  expect_error(
    run_vw_lm(
      formula = test_formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      save_cov = c("age", "not_a_real_term"),
      verbose = FALSE
    ),
    regexp = "not present in the model"
  )
})

test_that("run_vw_lm returns and saves extracted term covariance when save_cov is set", {

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    mtc = "fdr",
    save_cov = c("age", "wisdom"),
    seed = 42,
    n_cores = 1,
    verbose = FALSE
  )

  expect_true("cov" %in% names(result))
  expect_s4_class(result$cov, "FBM")

  cov_mgh_files <- list.files(outp_dir, pattern = "\\.cov\\.mgh$",
                              recursive = TRUE, full.names = TRUE)
  expect_true(length(cov_mgh_files) >= 1)
})

# ── save_residuals: residual matrix persistence through run_vw_lm() ─────────

test_that("run_vw_lm persists residuals matrix to disk when save_residuals = TRUE", {

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage",
    seed = 42,
    n_cores = 1,
    FS_HOME = fs_home,
    save_residuals = TRUE,
    verbose = FALSE
  )

  # The FBM backing file (.rds) should now exist on disk
  expect_true(file.exists(result$resid$rds))
  expect_true(file.exists(result$resid$backingfile))

  # residuals.mgh should still not be written
  mgh_resid_files <- list.files(outp_dir, pattern = "residuals\\.mgh$",
                                recursive = TRUE, full.names = TRUE)
  expect_length(mgh_resid_files, 0)

  # The saved FBM should be re-loadable and match the in-memory matrix
  reloaded <- bigstatsr::big_attach(result$resid$rds)
  expect_equal(reloaded[], result$resid[])
})
