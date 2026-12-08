# Brain as exposure (e.g. `bmi ~ vw_thickness + age`) in the single-level
# pipeline: the closed-form Frisch-Waugh-Lovell solution is checked against
# literal per-vertex `stats::lm()` fits (no FreeSurfer / brain data needed).

make_bx_data <- function(n = 150, k = 20, seed = 1) {

  withr::local_seed(seed, .rng_kind = "Mersenne-Twister")

  pheno <- data.frame(age = stats::rnorm(n),
                      sex = factor(sample(c("F", "M"), n, replace = TRUE)),
                      w = stats::runif(n, 0.5, 2))

  Y <- matrix(stats::rnorm(n * k), n, k)

  pheno$bmi <- stats::rnorm(n) + 0.5 * Y[, 1] + 0.3 * pheno$age

  list(pheno = pheno, Y = Y)
}

# Fit `formula` at every vertex with stats::lm, the brain in `vw_thickness`
ref_bx_lm <- function(formula, pheno, Y, weights = NULL) {
  lapply(seq_len(ncol(Y)), function(v) {
    d <- pheno
    d$vw_thickness <- Y[, v]
    d$.w <- if (is.null(weights)) 1 else d[[weights]]
    stats::lm(formula, data = d, weights = .w)
  })
}

expect_matches_lm <- function(formula, weights = NULL, cov = NULL) {

  td <- make_bx_data()

  tpl <- precompile_lm(formula, list(td$pheno), weights = weights,
                       verbose = FALSE)
  res <- fit_chunk_lm(td$Y[tpl$keep, ], tpl, cov_eff = cov)
  ref <- ref_bx_lm(formula, td$pheno, td$Y, weights = weights)

  expect_s3_class(tpl, "vw_lm_bx_template")
  expect_identical(tpl$terms, names(stats::coef(ref[[1]])))
  expect_true(all(res$ok))

  for (v in seq_along(ref)) {
    fit <- ref[[v]]
    s <- summary(fit)

    expect_equal(res$coef[, v], unname(s$coefficients[, 1]), tolerance = 1e-8)
    expect_equal(res$se[, v], unname(s$coefficients[, 2]), tolerance = 1e-8)
    expect_equal(res$p[, v], unname(s$coefficients[, 4]), tolerance = 1e-8)

    expect_equal(res$mfit[, v],
                 c(s$r.squared, s$adj.r.squared, s$sigma, stats::AIC(fit)),
                 tolerance = 1e-8)

    if (!is.null(cov)) {
      expect_equal(res$cov[1, v], stats::vcov(fit)[cov[1], cov[2]],
                   tolerance = 1e-8)
    }
  }
}

# ==============================================================================
test_that("the brain can be found on either side of the formula", {

  expect_equal(get_brain_role(vw_thickness ~ age)$role, "outcome")

  b <- get_brain_role(bmi ~ vw_area * sex + age)
  expect_equal(b$role, "exposure")
  expect_equal(b$var, "vw_area")
  expect_equal(b$outcome, "bmi")

  expect_error(get_brain_role(vw_area ~ vw_thickness + age), "both sides")
  expect_error(get_brain_role(bmi ~ vw_area + vw_thickness), "More than one")
  expect_error(get_brain_role(bmi + age ~ vw_area), "single")
})

test_that("check_formula only allows the brain as exposure when asked", {

  # Pipelines other than run_vw_lm keep rejecting it
  expect_error(check_formula(bmi ~ vw_thickness + age), "right-hand side")

  expect_equal(check_formula(bmi ~ vw_thickness + age, allow_exposure = TRUE),
               "thickness")
  expect_error(check_formula(bmi ~ vw_banana + age, allow_exposure = TRUE),
               "brain surface metric")

  # ... and the brain variable is not required in the phenotype data
  d <- make_bx_data()$pheno
  d$folder_id <- paste0("sub-", seq_len(nrow(d)))
  expect_no_error(check_data_frame(d, "folder_id", bmi ~ vw_thickness + age))
  expect_error(check_data_frame(d, "folder_id", iq ~ vw_thickness + age),
               "not present in the data")
})

test_that("unpack_formula includes the brain terms", {
  d <- make_bx_data()$pheno
  expect_identical(
    unpack_formula(bmi ~ age + vw_thickness * sex, d),
    c("(Intercept)", "age", "vw_thickness", "sexM", "vw_thickness:sexM"))
})

# ==============================================================================
test_that("fit_chunk_lm reproduces stats::lm with the brain as exposure", {
  expect_matches_lm(bmi ~ vw_thickness + age + sex)
})

test_that("... weighted", {
  expect_matches_lm(bmi ~ vw_thickness + age + sex, weights = "w")
})

test_that("... with brain interactions (closed-form 2x2 solve)", {
  expect_matches_lm(bmi ~ age + vw_thickness * sex, cov = c(3L, 5L))
  expect_matches_lm(bmi ~ age + vw_thickness * sex, weights = "w",
                    cov = c(2L, 3L))
})

test_that("... with many brain terms (general solve)", {
  expect_matches_lm(bmi ~ vw_thickness * sex * age, cov = c(1L, 6L))
})

test_that("... without an intercept or any covariate", {
  expect_matches_lm(bmi ~ 0 + vw_thickness)
  expect_matches_lm(bmi ~ 0 + vw_thickness + age)
})

test_that("... covariance between two covariates", {
  expect_matches_lm(bmi ~ vw_thickness + age + sex, cov = c(3L, 4L))
})

test_that("observations with a missing outcome are dropped", {

  td <- make_bx_data()
  td$pheno$bmi[c(2, 9)] <- NA
  td$pheno$age[5] <- NA

  tpl <- precompile_lm(bmi ~ vw_thickness + age, list(td$pheno), verbose = FALSE)
  expect_identical(tpl$keep, setdiff(seq_len(nrow(td$pheno)), c(2L, 5L, 9L)))

  res <- fit_chunk_lm(td$Y[tpl$keep, ], tpl)
  ref <- ref_bx_lm(bmi ~ vw_thickness + age, td$pheno, td$Y)

  expect_equal(res$coef, sapply(ref, stats::coef), tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("multiple imputation pools the per-imputation fits", {

  td <- make_bx_data()

  # The outcome and a covariate are "imputed"
  data_list <- lapply(1:3, function(i) {
    d <- td$pheno
    if (i > 1) {
      d$bmi <- d$bmi + stats::rnorm(nrow(d), 0, 0.2)
      d$age <- d$age + stats::rnorm(nrow(d), 0, 0.2)
    }
    d
  })

  f <- bmi ~ vw_thickness + age + sex
  tpl <- precompile_lm(f, data_list, verbose = FALSE)
  res <- fit_chunk_lm(td$Y, tpl, cov_eff = c(2L, 3L))

  refs <- lapply(data_list, function(d) ref_bx_lm(f, d, td$Y))
  qhat <- lapply(refs, function(r) sapply(r, stats::coef))
  se <- lapply(refs, function(r) sapply(r, function(x) sqrt(diag(stats::vcov(x)))))
  pooled <- pool_chunk(qhat, se, m = 3, df_com = tpl$df)

  expect_equal(res$coef, pooled$coef, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(res$se, pooled$se, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(res$p, pooled$p, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("degenerate vertices are flagged and dropped", {

  td <- make_bx_data()
  td$Y[, 3] <- 5                 # constant: collinear with the intercept
  td$Y[, 7] <- 2 * td$pheno$age  # collinear with a covariate

  tpl <- precompile_lm(bmi ~ vw_thickness + age, list(td$pheno), verbose = FALSE)
  res <- fit_chunk_lm(td$Y, tpl)

  expect_identical(which(!res$ok), c(3L, 7L))
  expect_equal(ncol(res$coef), ncol(td$Y) - 2L)
  expect_equal(ncol(res$resid), ncol(td$Y) - 2L)
  expect_true(all(is.finite(res$p)))
})

test_that("the brain must enter the model linearly", {

  d <- make_bx_data()$pheno

  for (f in list(bmi ~ log(vw_thickness) + age,
                 bmi ~ poly(vw_thickness, 2) + age,
                 bmi ~ I(vw_thickness^2) + age,
                 bmi ~ scale(vw_thickness) + age)) {
    expect_error(precompile_lm(f, list(d), verbose = FALSE), "linearly",
                 info = deparse(f))
  }

  # A linear rescaling is fine
  expect_no_error(precompile_lm(bmi ~ I(2 * vw_thickness) + age, list(d),
                                verbose = FALSE))
})

test_that("the outcome must be numeric", {
  d <- make_bx_data()$pheno
  expect_error(precompile_lm(sex ~ vw_thickness + age, list(d), verbose = FALSE),
               "numeric")
})

# ==============================================================================
# Permutations (TFCE): Freedman-Lane with the reduced model y ~ covariates

naive_bx_perm <- function(formula, data_list, Y, perm, weights = NULL) {

  tpl <- precompile_lm(formula, data_list, weights = weights, verbose = FALSE)
  k <- tpl$brain_cols

  qhat <- se <- vector("list", length(data_list))

  for (i in seq_along(data_list)) {
    d <- data_list[[i]]
    d$.w <- if (is.null(weights)) 1 else d[[weights]]
    # Reduced model: everything but the brain
    red <- stats::lm(stats::update(formula, . ~ . - vw_thickness), data = d,
                     weights = .w)
    f0 <- stats::fitted(red)
    r0 <- stats::residuals(red)

    qhat[[i]] <- se[[i]] <- matrix(NA_real_, nrow(perm), ncol(Y))

    for (pp in seq_len(nrow(perm))) {
      d$ystar <- f0 + r0[perm[pp, ]]
      for (v in seq_len(ncol(Y))) {
        d$vw_thickness <- Y[, v]
        fit <- stats::lm(stats::update(formula, ystar ~ .), data = d,
                         weights = .w)
        s <- summary(fit)$coefficients
        qhat[[i]][pp, v] <- s[k, 1]
        se[[i]][pp, v] <- s[k, 2]
      }
    }
  }

  pool_chunk(qhat, se, m = length(data_list), df_com = tpl$df)$t
}

test_that("permuted t-maps equal naive Freedman-Lane refits", {

  td <- make_bx_data(n = 60, k = 6)
  f <- bmi ~ vw_thickness + age + sex

  data_list <- list(td$pheno, transform(td$pheno, bmi = bmi + 0.1 * age))

  withr::local_seed(2)
  pm <- make_perm_matrix(60, 8)

  for (w in list(NULL, "w")) {
    tpl <- precompile_lm(f, data_list, weights = w, verbose = FALSE)
    perm_fun <- make_perm_fun(tpl, k = tpl$brain_cols, perm = pm)

    got <- perm_fun(td$Y, seq_len(ncol(td$Y)))
    ref <- naive_bx_perm(f, data_list, td$Y, perm = pm$perm, weights = w)

    expect_equal(got, ref, tolerance = 1e-8, info = paste("weights:", w))
  }
})

test_that("permutations refuse non-brain terms and brain interactions", {

  d <- make_bx_data()$pheno
  pm <- make_perm_matrix(nrow(d), 5)

  tpl <- precompile_lm(bmi ~ vw_thickness + age, list(d), verbose = FALSE)
  expect_error(make_perm_fun(tpl, k = 3L, perm = pm), "only test the brain term")

  tpl2 <- precompile_lm(bmi ~ vw_thickness * sex, list(d), verbose = FALSE)
  expect_error(make_perm_fun(tpl2, k = 2L, perm = pm), "without brain interactions")
})

# ==============================================================================
# End-to-end, on the fsaverage3 fixture (no FreeSurfer needed for fdr / tfce)

fs3_dir <- test_path("fixtures", "fs3")
fs3_pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))

test_that("run_vw_lm runs with the brain as exposure", {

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

  stacks <- utils::read.table(file.path(outp_dir, "stack_names.txt"),
                              header = TRUE, sep = "\t")
  expect_identical(stacks$stack_name, c("(Intercept)", "vw_area", "age", "sexMale"))

  expect_true(file.exists(file.path(outp_dir, "lh.area.stack2.coef.mgh")))
  expect_true(file.exists(file.path(outp_dir, "lh.area.stack2.tfce_p.mgh")))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(smry$brain_role, "exposure")
  expect_equal(smry$outcome, "wisdom")
  expect_equal(smry$residual_df, nrow(fs3_pheno) - 4L)

  # Same numbers as a per-vertex lm (FBMs are single precision)
  ss <- build_supersubject(subj_dir = fs3_dir, folder_ids = fs3_pheno$folder_id,
                           supsubj_dir = withr::local_tempdir(), measure = "area",
                           hemi = "lh", fs_template = "fsaverage3", n_cores = 1,
                           save_rds = FALSE, verbose = FALSE)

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
    hemi = "lh", measure = "area", fs_template = "fsaverage5",
    fwhmc = "fwhm10", vw_mean = 6.5, vw_sd = 0.5, verbose = FALSE))

  pheno <- read.csv(file.path(sim_dir, "phenotype.csv"))
  outp_dir <- withr::local_tempdir()

  result <- run_vw_lm(age ~ vw_area + sex, pheno = pheno, subj_dir = sim_dir,
                      outp_dir = outp_dir, hemi = "lh",
                      fs_template = "fsaverage5", mtc = "rft",
                      FS_HOME = fs_home, cwp_thr = 0.05, verbose = FALSE)

  expect_true("rft_clust" %in% names(result))

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  fwhm <- smry$cluster_correction$rft$fwhm
  expect_true(is.finite(fwhm) && fwhm > 1)

  brain <- smry$results$rft$vw_area
  expect_gt(brain$n_clusters, 0L)
  expect_equal(brain$cluster_summary[[1]]$peak_ROI, "precentral")
})

test_that("run_vw_lm refuses TFCE on covariates with the brain as exposure", {

  skip_if_not_installed("igraph")

  expect_error(
    run_vw_lm(
      formula = wisdom ~ vw_area + age + sex,
      pheno = fs3_pheno,
      subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(),
      hemi = "lh",
      fs_template = "fsaverage3",
      mtc = "tfce",
      tfce_control = tfce_control(terms = "age", nperm = 20),
      FS_HOME = "",
      verbose = FALSE
    ),
    regexp = "only correct the brain term"
  )
})

test_that("the other pipelines reject the brain as exposure", {
  expect_error(
    run_vw_lmm(formula = wisdom ~ vw_area + age + (1 | id), pheno = fs3_pheno,
               subj_dir = fs3_dir, outp_dir = withr::local_tempdir(),
               verbose = FALSE),
    regexp = "only supported by"
  )
})
