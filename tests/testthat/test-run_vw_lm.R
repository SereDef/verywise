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

# ==============================================================================
# Multiple testing correction: vector `mtc`, and RFT
# ==============================================================================

test_that("run_vw_lm applies RFT cluster correction at fsaverage", {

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
  expect_true("rft_clust" %in% names(result))
  expect_s4_class(result$rft_clust, "FBM")
  # ... and `mcz` was not requested, so its container must be absent
  expect_false("mcz_clust" %in% names(result))

  # RFT output files carry the `grf` infix, so they cannot collide with `mcz`
  expect_true(file.exists(
    file.path(outp_dir, "lh.area.stack3.grf.th30.abs.sig.ocn.mgh")))
  # `fdr` was requested too, so its map is there as well
  expect_true(file.exists(file.path(outp_dir, "lh.area.stack3.fdr.mgh")))

  # The summary reports which corrections ran, and RFT's settings
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  # Recorded in the canonical order (mcz, rft, fdr, tfce), not as typed
  expect_equal(smry$multiple_testing_correction, c("rft", "fdr"))
  expect_true("rft" %in% names(smry$cluster_correction))
  expect_equal(smry$cluster_correction$rft$cluster_forming_threshold, 30)
})


test_that("run_vw_lm can apply mcz and rft in the same run", {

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
  expect_true(all(c("mcz_clust", "rft_clust") %in% names(result)))
  expect_s4_class(result$mcz_clust, "FBM")
  expect_s4_class(result$rft_clust, "FBM")

  # Both sets of cluster files coexist in one output directory
  expect_true(file.exists(
    file.path(outp_dir, "lh.area.stack3.cache.th30.abs.sig.ocn.mgh")))
  expect_true(file.exists(
    file.path(outp_dir, "lh.area.stack3.grf.th30.abs.sig.ocn.mgh")))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_setequal(names(smry$cluster_correction), c("mcz", "rft"))
  # The smoothness is estimated once and shared by both methods
  expect_equal(smry$cluster_correction$mcz$fwhm,
               smry$cluster_correction$rft$fwhm)
})


test_that("RFT corrects clusters at templates that have no CSD tables", {

  # This is the headline difference between the two cluster-wise methods:
  # FreeSurfer only ships Monte Carlo simulation tables for `fsaverage`, so
  # `mcz` cannot correct a lower-resolution run, while `rft` can.
  fs_home <- skip_if_no_freesurfer()

  skip_if(dir.exists(file.path(fs_home, "average", "mult-comp-cor", "fsaverage5")),
          "This FreeSurfer install does have fsaverage5 CSD tables")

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
  expect_true(file.exists(
    file.path(outp_dir, "lh.area.stack3.grf.th30.abs.sig.ocn.mgh")))

  # Cluster numbers are 0 (not in a cluster) or a positive label - never NA,
  # which is what the container would be initialised to if `build_output_fbm()`
  # failed to recognise the method-specific name
  clust <- result$rft_clust[1, ]
  expect_false(anyNA(clust))
  expect_true(all(clust >= 0))
})


test_that("run_vw_lm rejects unknown corrections", {

  expect_error(
    run_vw_lm(formula = test_formula, pheno = pheno, subj_dir = subj_dir,
              outp_dir = withr::local_tempdir(), mtc = "bogus", verbose = FALSE),
    regexp = "Unknown multiple testing correction")
})


test_that("tfce is accepted here but rejected by the lme4-based pipelines", {

  # `run_vw_lm` solves the model in closed form, so a permutation null is
  # affordable: it asks for settings rather than refusing.
  expect_error(
    run_vw_lm(formula = test_formula, pheno = pheno, subj_dir = subj_dir,
              outp_dir = withr::local_tempdir(), mtc = "tfce", verbose = FALSE),
    regexp = "tfce_control")

  # The mixed-model pipelines fit one lmer() per vertex, so they refuse and
  # point at the pipeline that can do it
  expect_error(check_mtc("tfce", call_fn = "run_vw_lmm"),
               regexp = "run_vw_lm")
})

# ==============================================================================
# TFCE (mtc = "tfce")
# ==============================================================================

# The fsaverage3 fixture plus the edge list shipped in inst/extdata means the
# whole TFCE path can be exercised without a FreeSurfer installation.
fs3_dir <- test_path("fixtures", "fs3")
fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))


test_that("run_vw_lm runs TFCE end-to-end without FreeSurfer", {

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
    tfce_control = tfce_control(terms = "age", nperm = 30, n_steps = 25,
                                   p = 0.5),
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  n_verts <- count_vertices("fsaverage3")

  # Four new containers, each one row per model term so they line up with coef
  for (nm in c("tfce", "tfce_p", "maxt_p", "tfce_clust")) {
    expect_true(nm %in% names(result), info = nm)
    expect_s4_class(result[[nm]], "FBM")
    expect_equal(dim(result[[nm]]), c(4L, n_verts), info = nm)
  }

  # No cluster-wise correction was requested
  expect_false(any(c("mcz_clust", "rft_clust") %in% names(result)))

  stacks <- utils::read.table(file.path(outp_dir, "stack_names.txt"),
                              header = TRUE, sep = "\t")
  k <- stacks$stack_number[stacks$stack_name == "age"]
  stack <- paste0("stack", k)

  # Output maps
  for (suffix in c("tfce.mgh", "tfce_p.mgh", "tfce_-log10p.mgh",
                   "maxt_p.mgh", "tfce.sig.ocn.mgh", "tfce.perm.rds")) {
    expect_true(
      file.exists(file.path(outp_dir, paste("lh.area", stack, suffix, sep = "."))),
      info = suffix)
  }

  # p-values are bounded by what 30 permutations can resolve
  p <- result$tfce_p[k, ]
  expect_true(all(is.finite(p)))
  expect_true(all(p >= 1 / 31 & p <= 1))

  # Terms that were not corrected keep their initial values, rather than 0 or NA
  other <- setdiff(seq_len(4L), k)[1]
  expect_true(all(result$tfce_p[other, ] == 1))

  # Cluster numbers are 0 or a positive label, never NA
  clust <- result$tfce_clust[k, ]
  expect_false(anyNA(clust))
  expect_true(all(clust >= 0))

  # The saved null has one entry per permutation, for later re-thresholding
  saved <- readRDS(file.path(outp_dir, paste("lh.area", stack, "tfce.perm.rds",
                                             sep = ".")))
  expect_length(saved$null_tfce, 30L)
  expect_length(saved$null_maxt, 30L)
  expect_equal(saved$term, "age")

  # The run records what it did
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$multiple_testing_correction, "tfce")
  expect_equal(smry$tfce_correction$nperm, 30)
  expect_equal(smry$tfce_correction$terms, "age")
})


test_that("TFCE detects a planted association", {

  skip_if_not_installed("igraph")

  # A dataset with a strong `age` effect in one ROI: TFCE must find it, which
  # is what distinguishes a working permutation null from one that is merely
  # well-formed.
  sim_dir <- withr::local_tempdir()

  set.seed(1)
  suppressMessages(simulate_longit_dataset(
    path = sim_dir,
    data_structure = list(site1 = list(sessions = c("01", "02"),
                                       n_subjects = 25)),
    roi_associations = list(precentral = c(age = 2.0)),
    hemi = "lh", measure = "area", fs_template = "fsaverage3",
    fwhmc = "fwhm10", vw_mean = 6.5, vw_sd = 0.5, verbose = FALSE))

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

  stacks <- utils::read.table(file.path(outp_dir, "stack_names.txt"),
                              header = TRUE, sep = "\t")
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
    tfce_control = tfce_control(terms = "age", nperm = 30, n_steps = 25,
                                   p = 0.5),
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  strict <- vw_tfce_threshold(outp_dir, hemi = "lh", measure = "area",
                             term = "age", p = 0.05,
                             fs_template = "fsaverage3", FS_HOME = "",
                             write = FALSE, verbose = FALSE)

  loose <- vw_tfce_threshold(outp_dir, hemi = "lh", measure = "area",
                             term = "age", p = 0.9,
                             fs_template = "fsaverage3", FS_HOME = "",
                             write = FALSE, verbose = FALSE)

  # A looser threshold can only ever keep more vertices
  expect_gte(sum(loose$label > 0), sum(strict$label > 0))

  # Writing updates the cluster map on disk
  ocn_file <- file.path(outp_dir, "lh.area.stack3.tfce.sig.ocn.mgh")
  before <- load_mgh(ocn_file)

  invisible(vw_tfce_threshold(outp_dir, hemi = "lh", measure = "area",
                              term = "age", p = 0.9,
                              fs_template = "fsaverage3", FS_HOME = "",
                              write = TRUE, verbose = FALSE))

  after <- load_mgh(ocn_file)
  expect_equal(sum(after > 0), sum(loose$label > 0))
  expect_gte(sum(after > 0), sum(before > 0))
})


test_that("vw_tfce_threshold errors informatively on bad input", {

  skip_if_not_installed("igraph")

  empty <- withr::local_tempdir()

  # No stack_names.txt at all
  expect_error(
    vw_tfce_threshold(empty, "lh", "area", "age", fs_template = "fsaverage3",
                      FS_HOME = "", verbose = FALSE),
    regexp = "stack_names")

  # A results directory without a TFCE run in it
  outp_dir <- withr::local_tempdir()
  run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir,
            outp_dir = outp_dir, hemi = "lh", fs_template = "fsaverage3",
            mtc = "fdr", FS_HOME = "", verbose = FALSE)

  expect_error(
    vw_tfce_threshold(outp_dir, "lh", "area", "age",
                      fs_template = "fsaverage3", FS_HOME = "", verbose = FALSE),
    regexp = "No saved TFCE permutation null")

  expect_error(
    vw_tfce_threshold(outp_dir, "lh", "area", "nonexistent_term",
                      fs_template = "fsaverage3", FS_HOME = "", verbose = FALSE),
    regexp = "not in")
})


test_that("TFCE requires tfce_control naming valid terms", {

  outp_dir <- withr::local_tempdir()

  # `mtc` asks for tfce but no settings were given
  expect_error(
    run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir,
              outp_dir = outp_dir, hemi = "lh", fs_template = "fsaverage3",
              mtc = "tfce", FS_HOME = "", verbose = FALSE),
    regexp = "tfce_control")

  # Settings given, but no terms named
  expect_error(
    run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir,
              outp_dir = outp_dir, hemi = "lh", fs_template = "fsaverage3",
              mtc = "tfce", tfce_control = tfce_control(),
              FS_HOME = "", verbose = FALSE),
    regexp = "does not name any term")

  # A term that is not in this model
  skip_if_not_installed("igraph")
  expect_error(
    run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir,
              outp_dir = outp_dir, hemi = "lh", fs_template = "fsaverage3",
              mtc = "tfce", tfce_control = tfce_control(terms = "iq"),
              FS_HOME = "", verbose = FALSE),
    regexp = "unknown term")
})


test_that("TFCE is reproducible for a given seed", {

  skip_if_not_installed("igraph")

  run_once <- function(seed, n_cores = 1) {
    outp_dir <- withr::local_tempdir()
    res <- run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir,
      outp_dir = outp_dir, hemi = "lh", fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(terms = "age", nperm = 25, n_steps = 20,
                                     p = 0.5),
      FS_HOME = "", seed = seed, n_cores = n_cores, chunk_size = 200,
      verbose = FALSE)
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

  fs_home <- skip_if_no_freesurfer()

  # FreeSurfer only ships Monte Carlo tables for fsaverage, so asking for "mcz"
  # at a lower resolution used to produce *no* cluster correction at all.
  skip_if(dir.exists(file.path(fs_home, "average", "mult-comp-cor", "fsaverage5")),
          "This FreeSurfer install does have fsaverage5 CSD tables")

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
    verbose = FALSE))

  # RFT ran in its place, so there IS a cluster correction
  expect_true("rft_clust" %in% names(result))
  expect_s4_class(result$rft_clust, "FBM")
  # ... and it is not mislabelled as the method that was asked for
  expect_false("mcz_clust" %in% names(result))

  # The files say which method actually ran
  expect_true(file.exists(
    file.path(outp_dir, "lh.area.stack3.grf.th30.abs.sig.ocn.mgh")))
  expect_false(file.exists(
    file.path(outp_dir, "lh.area.stack3.cache.th30.abs.sig.ocn.mgh")))

  # The summary lists the corrections that were actually applied, so it says
  # `rft` -- not the `mcz` that was asked for
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$multiple_testing_correction, "rft")
  expect_named(smry$cluster_correction, "rft")
})


test_that("the fallback does not fire when the table does exist", {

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
    verbose = FALSE)

  # At fsaverage the tables are there, so MCZ must run as asked
  expect_true("mcz_clust" %in% names(result))
  expect_false("rft_clust" %in% names(result))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$multiple_testing_correction, "mcz")
  expect_named(smry$cluster_correction, "mcz")
})


test_that("find_csd_table locates the simulation tables correctly", {

  fs_home <- skip_if_no_freesurfer()

  # Present for fsaverage at every integer smoothness 1-30
  expect_true(verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10)$available)
  expect_true(verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 1)$available)

  # Absent for the downsampled templates
  expect_false(verywise:::find_csd_table(fs_home, "fsaverage5", "lh", fwhm = 10)$available)

  # Absent for a threshold FreeSurfer ships no table for
  expect_false(
    verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10, mcz_thr = 25)$available)

  # A non-integer smoothness is rounded, not truncated: 10.9 -> fwhm11
  expect_match(verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10.9)$file,
               "fwhm11")
  expect_match(verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10.4)$file,
               "fwhm10")
})
