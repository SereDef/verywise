# The fsaverage3 fixture is small enough to run the whole pipeline, and the
# shipped mesh edge list means TFCE needs no FreeSurfer either.
test_that("run_vw_fastlmm rejects formulas it cannot solve in closed form", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

  outp_dir <- withr::local_tempdir()

  bad <- function(fml) {
    run_vw_fastlmm(
      fml,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "fdr",
      FS_HOME = "",
      verbose = FALSE
    )
  }

  # No random effect at all
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    bad(vw_area ~ sex + age)
  )
  # Random slope
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    bad(vw_area ~ age + (age | id))
  )
  # Crossed
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    bad(vw_area ~ age + (1 | id) + (1 | site))
  )
  # Interaction grouping
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    bad(vw_area ~ age + (1 | site:id))
  )
})

test_that("run_vw_fastlmm runs end-to-end", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + (1 | id)

  outp_dir <- withr::local_tempdir()

  result <- run_vw_fastlmm(
    formula = test_formula,
    pheno = fs3_pheno,
    subj_dir = fs3_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "fdr",
    FS_HOME = "",
    n_cores = 1,
    verbose = FALSE
  )

  n_verts <- count_vertices("fsaverage3")

  expect_type(result, "list")
  expect_named(result, c("coef", "se", "p", "mfit", "resid"))
  for (nm in c("coef", "se", "p", "mfit", "resid")) {
    expect_s4_class(result[[nm]], "FBM")
  }

  # 3 terms: intercept, sexMale, age
  expect_equal(dim(result$coef), c(3L, n_verts))
  # 5 fit statistics: lambda, icc, sigma2, tau2, aic
  expect_equal(dim(result$mfit), c(length(FASTLMM_FIT_STATS), n_verts))
  expect_equal(nrow(result$resid), nrow(fs3_pheno))

  # Fit statistic maps are named after the mixed-model statistics
  for (stat in FASTLMM_FIT_STATS) {
    expect_file_exists(file.path(outp_dir, paste0("lh.area.", stat, ".mgh")))
  }

  expect_file_exists(file.path(outp_dir, "lh.area.stack2.coef.mgh"))
  expect_file_exists(file.path(outp_dir, "lh.area.stack2.fdr.mgh"))

  # ICC must be the monotone transform of the variance ratio.
  # NOTE: the output containers are single precision (see `build_output_fbm()`),
  # so lambda and icc each keep about 7 significant digits and recomputing one
  # from the other cannot match to double precision.
  lambda <- result$mfit[1, ]
  icc <- result$mfit[2, ]
  ok <- is.finite(lambda) & is.finite(icc)
  expect_equal(icc[ok], lambda[ok] / (1 + lambda[ok]), tolerance = 1e-6)

  # R-squared and ICC in [0, 1]; the conditional R-squared adds the random
  # intercept to the marginal one
  r2c <- result$mfit[3, ok]
  r2m <- result$mfit[4, ok]
  expect_all_true(r2m >= 0 & r2c <= 1)
  expect_all_true(r2c >= r2m - 1e-6)
  expect_all_true(icc[ok] >= 0 & icc[ok] <= 1)

  # The summary records the random-effect structure
  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$model_type, "linear mixed model (closed form)")
  expect_equal(smry$random_intercept, "id")
  expect_equal(smry$n_groups, length(unique(fs3_pheno$id)))
  expect_true(smry$REML)
})

test_that("run_vw_fastlmm fits participant weights by pseudo-likelihood", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  ids <- unique(fs3_pheno$id)
  fs3_pheno$ipw <- withr::with_seed(1, runif(length(ids), 0.5, 3))[
    match(fs3_pheno$id, ids)
  ]

  run <- function(mtc = "fdr", REML = FALSE) {
    run_vw_fastlmm(
      vw_area ~ sex + age + (1 | id),
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      REML = REML,
      weights = "ipw",
      mtc = mtc,
      tfce_control = if ("tfce" %in% mtc) tfce_control(terms = "age"),
      FS_HOME = "",
      verbose = FALSE
    )
  }
  outp_dir <- withr::local_tempdir()
  result <- run()

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_match(smry$weights, "column 'ipw'")
  expect_equal(smry$standard_errors, "cluster-robust (CR1, by id)")
  expect_equal(smry$residual_df, length(ids) - 1L)
  expect_false(smry$REML)
  expect_all_true(is.na(result$mfit[5, ])) # no AIC

  outp_dir <- withr::local_tempdir()
  expect_snapshot(error = TRUE, transform = scrub_snapshot, {
    run(mtc = "tfce")
    run(REML = TRUE)
  })
})

test_that("run_vw_fastlmm agrees with run_vw_lmm", {
  skip_if_not_installed("lme4")

  # This is the test that the closed form really is the same model: the two
  # pipelines must give the same maps on the same data.
  sim_dir <- withr::local_tempdir()

  set.seed(808)
  suppressMessages(simulate_longit_dataset(
    path = sim_dir,
    data_structure = list(
      site1 = list(sessions = c("01", "02", "03"), n_subjects = 25)
    ),
    roi_associations = list(precentral = c(age = 1.0)),
    hemi = "lh",
    measure = "area",
    fs_template = "fsaverage3",
    fwhmc = "fwhm10",
    vw_mean = 6.5,
    vw_sd = 0.5,
    verbose = FALSE
  ))

  pheno <- read.csv(file.path(sim_dir, "phenotype.csv"))
  fml <- vw_area ~ age + sex + (1 | id)

  d_fast <- withr::local_tempdir()
  d_lmer <- withr::local_tempdir()

  fast <- run_vw_fastlmm(
    fml,
    pheno,
    subj_dir = sim_dir,
    outp_dir = d_fast,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "fdr",
    FS_HOME = "",
    verbose = FALSE
  )

  lmm <- run_vw_lmm(
    fml,
    pheno,
    subj_dir = sim_dir,
    outp_dir = d_lmer,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "fdr",
    FS_HOME = "",
    verbose = FALSE
  )

  for (j in 1:3) {
    a <- fast$coef[j, ]
    b <- lmm$coef[j, ]
    sa <- fast$se[j, ]
    sb <- lmm$se[j, ]
    ok <- is.finite(a) & is.finite(b) & is.finite(sb) & sb > 0

    # Judge the coefficient difference in units of its own standard error:
    # that is what any inference actually depends on
    expect_lt(max(abs(a[ok] - b[ok]) / sb[ok]), 0.05)
    expect_lt(max(abs(sa[ok] - sb[ok]) / sb[ok]), 0.05)
    expect_gt(cor(a[ok], b[ok]), 0.999)
  }

  # p-values, and the decisions they lead to
  pa <- fast$p[2, ]
  pb <- lmm$p[2, ]
  ok <- is.finite(pa) & is.finite(pb)
  expect_gt(cor(pa[ok], pb[ok]), 0.999)
  expect_gt(mean((pa[ok] < 0.05) == (pb[ok] < 0.05)), 0.98)

  # ICC and R-squared: rows 2-4 here, rows 5, 3, 4 of run_vw_lmm's mfit
  for (rows in list(c(2, 5), c(3, 3), c(4, 4))) {
    ia <- fast$mfit[rows[1], ]
    ib <- lmm$mfit[rows[2], ]
    ok <- is.finite(ia) & is.finite(ib)
    expect_lt(median(abs(ia[ok] - ib[ok])), 0.02)
  }
})

test_that("run_vw_fastlmm supports TFCE with block permutation", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + (1 | id)

  skip_if_not_installed("igraph")

  outp_dir <- withr::local_tempdir()

  result <- run_vw_fastlmm(
    formula = test_formula,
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
      p = 0.5,
      perm_type = "within_between"
    ),
    FS_HOME = "",
    n_cores = 1,
    save_optional_cluster_info = TRUE,
    verbose = FALSE
  )

  expect_all_true(
    c("tfce", "tfce_p", "maxt_p", "tfce_clust") %in% names(result)
  )

  stacks <- utils::read.table(
    file.path(outp_dir, "stack_names.txt"),
    header = TRUE,
    sep = "\t"
  )
  k <- stacks$stack_number[stacks$stack_name == "age"]

  p <- result$tfce_p[k, ]
  expect_all_true(is.finite(p))
  expect_all_true(p >= 1 / 31 & p <= 1)

  # Uncorrected terms keep their initial value
  other <- setdiff(seq_len(3L), k)[1]
  expect_all_true(result$tfce_p[other, ] == 1)

  expect_file_exists(file.path(
    outp_dir,
    paste0("lh.area.stack", k, ".tfce.p.mgh")
  ))

  # The saved null records the permutation scheme that produced it
  saved <- readRDS(file.path(
    outp_dir,
    paste0("lh.area.stack", k, ".tfce.perm.rds")
  ))
  expect_length(saved$null_tfce, 30L)
  expect_equal(saved$control$perm_type, "within_between")

  # The -log10p map is not written: tfce_p holds the same information
  expect_length(list.files(outp_dir, pattern = "log10p"), 0L)

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$cluster_correction$tfce$nperm, 30)
})

test_that("every permutation scheme runs in the pipeline", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + (1 | id)

  skip_if_not_installed("igraph")

  for (ty in c("within", "between", "within_between")) {
    outp_dir <- withr::local_tempdir()
    res <- suppressMessages(run_vw_fastlmm(
      formula = test_formula,
      pheno = fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(
        terms = "age",
        nperm = 10,
        n_steps = 10,
        p = 0.5,
        perm_type = ty
      ),
      FS_HOME = "",
      verbose = FALSE
    ))

    p <- res$tfce_p[3, ]
    expect_true(all(p >= 1 / 11 & p <= 1), info = ty)
  }
})

test_that("run_vw_fastlmm is reproducible and rejects bad input", {
  fs3_dir <- test_path("fixtures", "fs3")
  fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  test_formula <- vw_area ~ sex + age + (1 | id)

  skip_if_not_installed("igraph")

  run_once <- function(seed) {
    outp_dir <- withr::local_tempdir()
    res <- run_vw_fastlmm(
      test_formula,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = outp_dir,
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(
        terms = "age",
        nperm = 20,
        n_steps = 10,
        p = 0.5
      ),
      FS_HOME = "",
      seed = seed,
      verbose = FALSE
    )
    res$tfce_p[3, ]
  }

  expect_equal(run_once(42), run_once(42))

  # Unknown correction, and tfce without settings
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_fastlmm(
      test_formula,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(),
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "bogus",
      FS_HOME = "",
      verbose = FALSE
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_fastlmm(
      test_formula,
      fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(),
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      FS_HOME = "",
      verbose = FALSE
    )
  )
})
