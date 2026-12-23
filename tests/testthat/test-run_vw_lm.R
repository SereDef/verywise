# ==============================================================================
# End-to-end, on the fsaverage3 fixture (no FreeSurfer needed for fdr / tfce)

test_that("run_vw_lm runs with the brain as exposure", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = wisdom ~ vw_area + age + sex,
    pheno = fs3_pheno,
    subj_dir = fs3_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = c("fdr", "tfce"),
    tfce_control = tfce_control(terms = "vw_area", nperm = 20, n_steps = 25),
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  stacks <- utils::read.table(
    file.path(outp_dir, "stack_names.txt"),
    header = TRUE,
    sep = "\t"
  )
  expect_identical(
    stacks$stack_name,
    c("(Intercept)", "vw_area", "age", "sexMale")
  )

  expect_file_exists(file.path(outp_dir, "lh.area.stack2.coef.mgh"))
  expect_file_exists(file.path(outp_dir, "lh.area.stack2.tfce.p.mgh"))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$brain_role, "exposure")
  expect_equal(smry$outcome, "wisdom")
  expect_equal(smry$residual_df, nrow(fs3_pheno) - 4L)

  # Same numbers as a per-vertex lm (FBMs are single precision)
  ss <- build_supersubject(
    subj_dir = fs3_dir,
    folder_ids = fs3_pheno$folder_id,
    supsubj_dir = withr::local_tempdir(),
    measure = "area",
    hemi = "lh",
    fs_template = "fsaverage3",
    n_cores = 1,
    save_rds = FALSE,
    verbose = FALSE
  )

  modeled <- which(!is.na(result$coef[1, ]))
  expect_gt(length(modeled), 0)

  for (v in modeled[seq_len(min(10, length(modeled)))]) {
    d <- fs3_pheno
    d$vw_area <- ss[, v]
    s <- summary(stats::lm(wisdom ~ vw_area + age + sex, data = d))$coefficients
    expect_equal(result$coef[, v], unname(s[, 1]), tolerance = 1e-5)
    expect_equal(result$p[, v], unname(s[, 4]), tolerance = 1e-5)
  }
})

test_that("RFT cluster correction works with the brain as exposure", {
  fs_home <- skip_if_no_freesurfer()

  # A strong age effect in one ROI: with the brain as exposure (age ~ brain),
  # the same region must come out as a cluster. The smoothness is estimated
  # from the residualised brain data, so it must be a sensible value.
  sim_dir <- withr::local_tempdir()

  withr::local_seed(1, .rng_kind = "Mersenne-Twister")
  suppressMessages(simulate_longit_dataset(
    path = sim_dir,
    data_structure = list(site1 = list(sessions = "01", n_subjects = 80)),
    roi_associations = list(precentral = c(age = 2.0)),
    hemi = "lh",
    measure = "area",
    fs_template = "fsaverage5",
    fwhmc = "fwhm10",
    vw_mean = 6.5,
    vw_sd = 0.5,
    verbose = FALSE
  ))

  pheno <- read.csv(file.path(sim_dir, "phenotype.csv"))
  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    age ~ vw_area + sex,
    pheno = pheno,
    subj_dir = sim_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage5",
    mtc = "rft",
    FS_HOME = fs_home,
    cwp_thr = 0.05,
    verbose = FALSE
  )

  expect_in("rft_clust", names(result))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  fwhm <- smry$cluster_correction$rft$fwhm
  expect_all_true(is.finite(fwhm))
  expect_gt(fwhm, 1)

  brain <- smry$results$vw_area
  expect_gt(brain$n_rft_clusters, 0L)
  expect_equal(brain$rft_cluster_summary[[1]]$peak_ROI, "precentral")
})

test_that("run_vw_lm refuses TFCE on covariates with the brain as exposure", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      formula = wisdom ~ vw_area + age + sex,
      pheno = fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(),
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(terms = "age", nperm = 50),
      FS_HOME = "",
      verbose = FALSE
    )
  )
})

# Example data
# ==============================================================================
test_that("run_vw_lm rejects mixed model formulas", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      formula = vw_area ~ sex + age + (1 | id),
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = withr::local_tempdir(),
      hemi = "lh",
      verbose = FALSE
    )
  )
})

# ==============================================================================
test_that("run_vw_lm runs end-to-end with simulated data", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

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
  expect_named(result, c("coef", "se", "p", "mfit", "resid", "mcz_clust"))
  expect_s4_class(result$coef, "FBM")
  expect_s4_class(result$se, "FBM")
  expect_s4_class(result$p, "FBM")
  expect_s4_class(result$mfit, "FBM")
  expect_s4_class(result$resid, "FBM")
  expect_s4_class(result$mcz_clust, "FBM")

  # 4 terms (intercept, sexMale, age, wisdom) x all fsaverage vertices
  expect_equal(dim(result$coef), c(4, count_vertices("fsaverage")))
  # r2, r2adj, sigma, aic
  expect_equal(dim(result$mfit), c(4, count_vertices("fsaverage")))
  # one residual per observation
  expect_equal(nrow(result$resid), nrow(pheno))

  expect_file_exists(file.path(outp_dir, 'lh.area.stack1.coef.mgh'))
  expect_file_exists(file.path(outp_dir, 'lh.area.stack2.p.mgh'))
  expect_file_exists(file.path(
    outp_dir,
    'lh.area.stack3.cache.th30.abs.sig.ocn.mgh'
  ))

  # Model fit maps are named after the linear model statistics
  for (stat in c("r2", "r2adj", "sigma", "aic")) {
    expect_file_exists(file.path(outp_dir, paste0("lh.area.", stat, ".mgh")))
  }
  # ... and NOT after the mixed model ones
  expect_no_file(file.path(outp_dir, "lh.area.singular.mgh"))

  expect_file_exists(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_file_exists(file.path(outp_dir, "stack_names.txt"))

  # The summary describes the fit, including the (absence of) weights
  summ <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(summ$model_type, "linear model")
  expect_equal(summ$weights, "none")
  expect_equal(summ$pvalue_method, "t")
  expect_equal(summ$residual_df, nrow(pheno) - 4L)

  # Residuals should NOT be persisted to disk when save_residuals = FALSE
  expect_no_file(result$resid$rds)

  mgh_resid_files <- list.files(
    outp_dir,
    pattern = "residuals\\.mgh$",
    recursive = TRUE,
    full.names = TRUE
  )
  expect_length(mgh_resid_files, 0)
})

# ==============================================================================
test_that("run_vw_lm estimates match a vertex-by-vertex stats::lm", {
  withr::local_seed(3108)
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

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
  expect_disjoint(names(result), "clust")
  expect_file_exists(file.path(outp_dir, "lh.area.stack1.coef.mgh"))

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
    expect_equal(
      result$mfit[2, v],
      summary(fit)$adj.r.squared,
      tolerance = 1e-5
    )
    expect_equal(result$mfit[3, v], summary(fit)$sigma, tolerance = 1e-5)
    expect_equal(result$mfit[4, v], stats::AIC(fit), tolerance = 1e-5)

    expect_equal(
      result$resid[, v],
      unname(stats::residuals(fit)),
      tolerance = 1e-5
    )
  }
})

# ==============================================================================
test_that("run_vw_lm robust standard errors end-to-end", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  fs_home <- skip_if_no_freesurfer()
  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = vw_area ~ sex + age + wisdom,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    se_type = "robust",
    mtc = "fdr",
    verbose = FALSE
  )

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
  v <- which(!is.na(result$coef[1, ]))[1]
  X <- stats::model.matrix(~ sex + age + wisdom, pheno)
  V <- ref_sandwich(X, ss[, v])
  expect_equal(
    result$se[, v],
    sqrt(diag(V)),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$standard_errors, "robust (HC1)")
})

test_that("run_vw_lm gives the same results in parallel", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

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

  seq_res <- do.call(
    run_vw_lm,
    c(args, list(outp_dir = withr::local_tempdir(), n_cores = 1))
  )
  par_res <- do.call(
    run_vw_lm,
    c(args, list(outp_dir = withr::local_tempdir(), n_cores = 2))
  )

  expect_equal(seq_res$coef[], par_res$coef[])
  expect_equal(seq_res$se[], par_res$se[])
  expect_equal(seq_res$p[], par_res$p[])
  expect_equal(seq_res$mfit[], par_res$mfit[])
})

# ── save_cov: term covariance extraction through run_vw_lm() ─────────────────

test_that("run_vw_lm rejects save_cov with non-existent or wrong number of terms", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      formula = test_formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      save_cov = "age", # only one term, should error before any modeling starts
      verbose = FALSE
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      formula = test_formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      save_cov = c("age", "not_a_real_term"),
      verbose = FALSE
    )
  )
})

test_that("run_vw_lm returns and saves extracted term covariance when save_cov is set", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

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

  expect_in("cov", names(result))
  expect_s4_class(result$cov, "FBM")

  cov_mgh_files <- list.files(
    outp_dir,
    pattern = "\\.cov\\.mgh$",
    recursive = TRUE,
    full.names = TRUE
  )
  expect_gte(length(cov_mgh_files), 1)
})

# ── save_residuals: residual matrix persistence through run_vw_lm() ─────────

test_that("run_vw_lm persists residuals matrix to disk when save_residuals = TRUE", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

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
  expect_file_exists(result$resid$rds)
  expect_file_exists(result$resid$backingfile)

  # residuals.mgh should still not be written
  mgh_resid_files <- list.files(
    outp_dir,
    pattern = "residuals\\.mgh$",
    recursive = TRUE,
    full.names = TRUE
  )
  expect_length(mgh_resid_files, 0)

  # The saved FBM should be re-loadable and match the in-memory matrix
  reloaded <- bigstatsr::big_attach(result$resid$rds)
  expect_equal(reloaded[], result$resid[])
})

# ==============================================================================
# Multiple testing correction: vector `mtc`, and RFT
# ==============================================================================

test_that("run_vw_lm applies RFT cluster correction at fsaverage", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    mtc = c("fdr", "rft"),
    FS_HOME = fs_home,
    verbose = FALSE
  )

  # The RFT container is present and named after its method
  expect_in("rft_clust", names(result))
  expect_s4_class(result$rft_clust, "FBM")
  # ... and `mcz` was not requested, so its container must be absent
  expect_disjoint(names(result), "mcz_clust")

  # RFT output files carry the `grf` infix, so they cannot collide with `mcz`
  expect_file_exists(file.path(
    outp_dir,
    "lh.area.stack3.grf.th30.abs.sig.ocn.mgh"
  ))
  # `fdr` was requested too, so its map is there as well
  expect_file_exists(file.path(outp_dir, "lh.area.stack3.fdr.mgh"))

  # The summary reports which corrections ran, and RFT's settings
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  # Recorded in the canonical order (mcz, rft, fdr, tfce), not as typed
  expect_equal(smry$multiple_testing_correction, c("rft", "fdr"))
  expect_in("rft", names(smry$cluster_correction))
  expect_equal(smry$cluster_correction$rft$cluster_forming_threshold, 30)
})

test_that("run_vw_lm can apply mcz and rft in the same run", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    mtc = c("mcz", "rft"),
    FS_HOME = fs_home,
    verbose = FALSE
  )

  # Two independent cluster containers, one per method
  expect_all_true(c("mcz_clust", "rft_clust") %in% names(result))
  expect_s4_class(result$mcz_clust, "FBM")
  expect_s4_class(result$rft_clust, "FBM")

  # Both sets of cluster files coexist in one output directory
  expect_file_exists(file.path(
    outp_dir,
    "lh.area.stack3.cache.th30.abs.sig.ocn.mgh"
  ))
  expect_file_exists(file.path(
    outp_dir,
    "lh.area.stack3.grf.th30.abs.sig.ocn.mgh"
  ))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_setequal(names(smry$cluster_correction), c("mcz", "rft"))
  # The smoothness is estimated once and shared by both methods
  expect_equal(
    smry$cluster_correction$mcz$fwhm,
    smry$cluster_correction$rft$fwhm
  )
})

test_that("RFT corrects clusters at templates that have no CSD tables", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  # This is the headline difference between the two cluster-wise methods:
  # FreeSurfer only ships Monte Carlo simulation tables for `fsaverage`, so
  # `mcz` cannot correct a lower-resolution run, while `rft` can.
  fs_home <- skip_if_no_freesurfer()

  skip_if(
    dir.exists(file.path(fs_home, "average", "mult-comp-cor", "fsaverage5")),
    "This FreeSurfer install does have fsaverage5 CSD tables"
  )

  outp_dir <- withr::local_tempdir()

  # The fixture surfaces were written at `fsaverage` resolution, so asking for
  # `fsaverage5` downsamples them and (rightly) warns. That is a property of the
  # fixture, not of the correction being tested here.
  result <- suppressWarnings(run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage5",
    mtc = "rft",
    FS_HOME = fs_home,
    verbose = FALSE
  ))

  expect_s4_class(result$rft_clust, "FBM")
  expect_equal(ncol(result$rft_clust), count_vertices("fsaverage5"))
  expect_file_exists(file.path(
    outp_dir,
    "lh.area.stack3.grf.th30.abs.sig.ocn.mgh"
  ))

  # Cluster numbers are 0 (not in a cluster) or a positive label - never NA,
  # which is what the container would be initialised to if `build_output_fbm()`
  # failed to recognise the method-specific name
  clust <- result$rft_clust[1, ]
  expect_all_false(is.na(clust))
  expect_all_true(clust >= 0)
})

test_that("run_vw_lm rejects unknown corrections", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      formula = test_formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = withr::local_tempdir(),
      mtc = "bogus",
      verbose = FALSE
    )
  )
})

test_that("tfce is accepted here but rejected by the lme4-based pipelines", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  # `run_vw_lm` solves the model in closed form, so a permutation null is
  # affordable: it asks for settings rather than refusing.
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      formula = test_formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = withr::local_tempdir(),
      mtc = "tfce",
      verbose = FALSE
    )
  )

  # The mixed-model pipelines fit one lmer() per vertex, so they refuse and
  # point at the pipeline that can do it
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc("tfce", call_fn = "run_vw_lmm")
  )
})

# ==============================================================================
# TFCE (mtc = "tfce")
# ==============================================================================

# The fsaverage3 fixture plus the edge list shipped in inst/extdata means the
# whole TFCE path can be exercised without a FreeSurfer installation.
test_that("run_vw_lm runs TFCE end-to-end without FreeSurfer", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = vw_area ~ sex + age + wisdom,
    pheno = fs3_pheno,
    subj_dir = fs3_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "tfce",
    tfce_control = tfce_control(
      terms = "age",
      nperm = 30,
      n_steps = 25,
      p = 0.5
    ),
    save_optional_cluster_info = TRUE,
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  n_verts <- count_vertices("fsaverage3")

  # Four new containers, each one row per model term so they line up with coef
  for (nm in c("tfce", "tfce_p", "maxt_p", "tfce_clust")) {
    expect_contains(names(result), nm)
    expect_s4_class(result[[nm]], "FBM")
    expect_equal(dim(result[[nm]]), c(4L, n_verts), info = nm)
  }

  # No cluster-wise correction was requested
  expect_all_false(c("mcz_clust", "rft_clust") %in% names(result))

  stacks <- utils::read.table(
    file.path(outp_dir, "stack_names.txt"),
    header = TRUE,
    sep = "\t"
  )
  k <- stacks$stack_number[stacks$stack_name == "age"]
  stack <- paste0("stack", k)

  # Output maps (the permutation null because of save_optional_cluster_info)
  for (suffix in c(
    "tfce.p.mgh",
    "maxt.p.mgh",
    "tfce.sig.ocn.mgh",
    "tfce.perm.rds"
  )) {
    expect_file_exists(
      file.path(outp_dir, paste("lh.area", stack, suffix, sep = "."))
    )
  }

  # The TFCE statistic itself is never written
  expect_false(file.exists(
    file.path(outp_dir, paste("lh.area", stack, "tfce.mgh", sep = "."))
  ))

  # The -log10p map is not written: tfce_p holds the same information
  expect_length(list.files(outp_dir, pattern = "log10p"), 0L)

  # p-values are bounded by what 30 permutations can resolve
  p <- result$tfce_p[k, ]
  expect_all_true(is.finite(p))
  expect_all_true(p >= 1 / 31 & p <= 1)

  # Terms that were not corrected keep their initial values, rather than 0 or NA
  other <- setdiff(seq_len(4L), k)[1]
  expect_all_true(result$tfce_p[other, ] == 1)

  # Cluster numbers are 0 or a positive label, never NA
  clust <- result$tfce_clust[k, ]
  expect_all_false(is.na(clust))
  expect_all_true(clust >= 0)

  # The saved null has one entry per permutation, for later re-thresholding
  saved <- readRDS(file.path(
    outp_dir,
    paste("lh.area", stack, "tfce.perm.rds", sep = ".")
  ))
  expect_length(saved$null_tfce, 30L)
  expect_length(saved$null_maxt, 30L)
  expect_equal(saved$term, "age")

  # The run records what it did
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$multiple_testing_correction, "tfce")
  expect_equal(smry$cluster_correction$tfce$nperm, 30)
  expect_equal(smry$cluster_correction$tfce$terms, "age")

  # Results are per term; only the corrected term carries TFCE keys
  expect_named(smry$results, stacks$stack_name)
  expect_named(smry$results$sexMale, "coef_summary")
  age <- smry$results$age
  expect_equal(age$n_tfce_clusters, max(clust))

  # The peak of each cluster is its largest |t|, and n_maxt_sig counts the
  # vertices that are significant on their own
  tmap <- result$coef[k, ] / result$se[k, ]
  maxt_p <- result$maxt_p[k, ]
  for (row in age$tfce_cluster_summary) {
    idx <- which(clust == row$cluster_id)
    expect_equal(row$cluster_size, length(idx))
    # Numbered from 0, as FreeSurfer (and the mcz / rft peaks) do
    expect_equal(row$peak_id, idx[which.max(abs(tmap[idx]))] - 1L)
    expect_equal(row$n_maxt_sig, sum(maxt_p[idx] <= 0.5))
  }
})

test_that("TFCE detects a planted association", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  # A dataset with a strong `age` effect in one ROI: TFCE must find it, which
  # is what distinguishes a working permutation null from one that is merely
  # well-formed.
  sim_dir <- withr::local_tempdir()

  set.seed(1)
  suppressMessages(simulate_longit_dataset(
    path = sim_dir,
    data_structure = list(
      site1 = list(sessions = c("01", "02"), n_subjects = 25)
    ),
    roi_associations = list(precentral = c(age = 2.0)),
    hemi = "lh",
    measure = "area",
    fs_template = "fsaverage3",
    fwhmc = "fwhm10",
    vw_mean = 6.5,
    vw_sd = 0.5,
    verbose = FALSE
  ))

  pheno <- read.csv(file.path(sim_dir, "phenotype.csv"))

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = vw_area ~ age + sex,
    pheno = pheno,
    subj_dir = sim_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "tfce",
    tfce_control = tfce_control(terms = "age", nperm = 100, n_steps = 50),
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  stacks <- utils::read.table(
    file.path(outp_dir, "stack_names.txt"),
    header = TRUE,
    sep = "\t"
  )
  k <- stacks$stack_number[stacks$stack_name == "age"]

  p <- result$tfce_p[k, ]

  # The effect is strong, so it should reach the resolution floor of 100 perms
  expect_lt(min(p), 0.05)
  expect_gt(sum(p <= 0.05), 0L)

  # ... and produce at least one cluster
  expect_gt(max(result$tfce_clust[k, ]), 0L)

  # The enhanced map is non-trivial where the effect is
  expect_gt(max(abs(result$tfce[k, ])), 0)
})

test_that("vw_tfce_threshold re-thresholds without re-permuting", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = vw_area ~ sex + age + wisdom,
    pheno = fs3_pheno,
    subj_dir = fs3_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "tfce",
    tfce_control = tfce_control(
      terms = "age",
      nperm = 30,
      n_steps = 25,
      p = 0.5
    ),
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  # Without save_optional_cluster_info the null is not saved, and is not needed
  expect_length(list.files(outp_dir, pattern = "perm\\.rds$"), 0L)

  strict <- vw_tfce_threshold(
    outp_dir,
    hemi = "lh",
    measure = "area",
    term = "age",
    p = 0.05,
    fs_template = "fsaverage3",
    FS_HOME = "",
    write = FALSE,
    verbose = FALSE
  )

  loose <- vw_tfce_threshold(
    outp_dir,
    hemi = "lh",
    measure = "area",
    term = "age",
    p = 0.9,
    fs_template = "fsaverage3",
    FS_HOME = "",
    write = FALSE,
    verbose = FALSE
  )

  # A looser threshold can only ever keep more vertices
  expect_gte(sum(loose$label > 0), sum(strict$label > 0))

  # Same clusters as the run itself at the run's threshold
  same <- vw_tfce_threshold(
    outp_dir,
    hemi = "lh",
    measure = "area",
    term = "age",
    p = 0.5,
    fs_template = "fsaverage3",
    FS_HOME = "",
    write = FALSE,
    verbose = FALSE
  )
  expect_equal(same$label, as.integer(result$tfce_clust[3, ]))

  # Writing updates the cluster map on disk
  ocn_file <- file.path(outp_dir, "lh.area.stack3.tfce.sig.ocn.mgh")
  before <- load_mgh(ocn_file)

  invisible(vw_tfce_threshold(
    outp_dir,
    hemi = "lh",
    measure = "area",
    term = "age",
    p = 0.9,
    fs_template = "fsaverage3",
    FS_HOME = "",
    write = TRUE,
    verbose = FALSE
  ))

  after <- load_mgh(ocn_file)
  expect_equal(sum(after > 0), sum(loose$label > 0))
  expect_gte(sum(after > 0), sum(before > 0))
})

test_that("vw_tfce_threshold errors informatively on bad input", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  empty <- withr::local_tempdir()

  # No stack_names.txt at all
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    vw_tfce_threshold(
      empty,
      "lh",
      "area",
      "age",
      fs_template = "fsaverage3",
      FS_HOME = "",
      verbose = FALSE
    )
  )

  # A results directory without a TFCE run in it
  outp_dir <- withr::local_tempdir()
  run_vw_lm(
    vw_area ~ sex + age,
    fs3_pheno,
    subj_dir = fs3_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "fdr",
    FS_HOME = "",
    verbose = FALSE
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    vw_tfce_threshold(
      outp_dir,
      "lh",
      "area",
      "age",
      fs_template = "fsaverage3",
      FS_HOME = "",
      verbose = FALSE
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    vw_tfce_threshold(
      outp_dir,
      "lh",
      "area",
      "nonexistent_term",
      fs_template = "fsaverage3",
      FS_HOME = "",
      verbose = FALSE
    )
  )
})

test_that("TFCE requires tfce_control naming valid terms", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  outp_dir <- withr::local_tempdir()

  # `mtc` asks for tfce but no settings were given
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      vw_area ~ sex + age,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      FS_HOME = "",
      verbose = FALSE
    )
  )

  # Settings given, but no terms named
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      vw_area ~ sex + age,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(),
      FS_HOME = "",
      verbose = FALSE
    )
  )

  # A term that is not in this model
  skip_if_not_installed("igraph")
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_lm(
      vw_area ~ sex + age,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(terms = "iq"),
      FS_HOME = "",
      verbose = FALSE
    )
  )
})

test_that("TFCE is reproducible for a given seed", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  skip_if_not_installed("igraph")

  run_once <- function(seed, n_cores = 1) {
    outp_dir <- withr::local_tempdir()
    res <- run_vw_lm(
      vw_area ~ sex + age,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(
        terms = "age",
        nperm = 25,
        n_steps = 20,
        p = 0.5
      ),
      FS_HOME = "",
      seed = seed,
      n_cores = n_cores,
      chunk_size = 200,
      verbose = FALSE
    )
    res$tfce_p[3, ]
  }

  expect_equal(run_once(42), run_once(42))
  # A different seed draws different permutations, so the null differs
  expect_false(isTRUE(all.equal(run_once(42), run_once(7))))
  # The same seed gives the same result when the work is split across cores
  skip_on_cran()
  expect_equal(run_once(42, n_cores = 2), run_once(42))
})

# ==============================================================================
# MCZ -> RFT fallback
# ==============================================================================

test_that("mcz falls back to rft when no simulation table exists", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  fs_home <- skip_if_no_freesurfer()

  # FreeSurfer only ships Monte Carlo tables for fsaverage, so asking for "mcz"
  # at a lower resolution used to produce *no* cluster correction at all.
  skip_if(
    dir.exists(file.path(fs_home, "average", "mult-comp-cor", "fsaverage5")),
    "This FreeSurfer install does have fsaverage5 CSD tables"
  )

  outp_dir <- withr::local_tempdir()

  result <- suppressWarnings(run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage5",
    mtc = "mcz",
    FS_HOME = fs_home,
    verbose = FALSE
  ))

  # RFT ran in its place, so there IS a cluster correction
  expect_in("rft_clust", names(result))
  expect_s4_class(result$rft_clust, "FBM")
  # ... and it is not mislabelled as the method that was asked for
  expect_disjoint(names(result), "mcz_clust")

  # The files say which method actually ran
  expect_file_exists(file.path(
    outp_dir,
    "lh.area.stack3.grf.th30.abs.sig.ocn.mgh"
  ))
  expect_no_file(file.path(
    outp_dir,
    "lh.area.stack3.cache.th30.abs.sig.ocn.mgh"
  ))

  # The summary lists the corrections that were actually applied, so it says
  # `rft` -- not the `mcz` that was asked for
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$multiple_testing_correction, "rft")
  expect_named(smry$cluster_correction, "rft")
})

test_that("the fallback does not fire when the table does exist", {
  subj_dir <- test_path("fixtures", "fs7")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + wisdom

  fs_home <- skip_if_no_freesurfer()

  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(
    formula = test_formula,
    pheno = pheno,
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage",
    mtc = "mcz",
    FS_HOME = fs_home,
    verbose = FALSE
  )

  # At fsaverage the tables are there, so MCZ must run as asked
  expect_in("mcz_clust", names(result))
  expect_disjoint(names(result), "rft_clust")

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$multiple_testing_correction, "mcz")
  expect_named(smry$cluster_correction, "mcz")
})
