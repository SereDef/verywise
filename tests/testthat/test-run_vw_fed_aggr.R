# NOTE on resolution. The federated fixture is generated with
# `roi_subset = "frontalpole"` at *fsaverage* resolution, so only the 272
# vertices of that ROI hold data and every other vertex is exactly 0 (which
# `select_vertices()` then drops). Asking for a lower-resolution template
# downsamples by keeping the first N vertex indices, and the frontal pole sits
# late in the fsaverage ordering: fsaverage3 would leave just 2 usable
# vertices, fsaverage4 five. So these tests run at the fixture's native
# resolution, where all 272 are available.
FED_TEMPLATE <- "fsaverage"
fed_dir <- test_path("fixtures", "fed")
fed_formula <- vw_area ~ sex + age
fed_sites <- c("site1", "site2", "site3")

# Run the local step for every site and stage the shareable payloads
stage_payloads <- function() {
  work <- withr::local_tempdir(.local_envir = parent.frame())
  for (site in fed_sites) {
    suppressWarnings(suppressMessages(run_vw_fed_local(
      site_name = site,
      formula = fed_formula,
      pheno = file.path(fed_dir, site, "phenotype.csv"),
      subj_dir = file.path(fed_dir, site),
      outp_dir = work,
      fs_template = FED_TEMPLATE,
      verbose = FALSE)))
    compress_local(outp_dir = work, site_name = site)
  }
  work
}


test_that("run_vw_fed_aggr writes .mgh output and applies FDR", {

  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  res <- suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites,
    formula = fed_formula,
    inpt_dir = work,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = FED_TEMPLATE,
    mtc = "fdr",
    verbose = FALSE))

  # Returned containers are named as in every other pipeline
  expect_named(res, c("coef", "se", "p", "mfit"))
  for (nm in names(res)) expect_s4_class(res[[nm]], "FBM")

  n_verts <- count_vertices(FED_TEMPLATE)
  expect_equal(dim(res$coef), c(3L, n_verts))      # intercept, sexMale, age
  expect_equal(dim(res$mfit), c(length(FASTLMM_FIT_STATS), n_verts))

  # One set of maps per model term, plus the variance components
  for (k in 1:3) {
    for (stat in c("coef", "se", "p", "fdr")) {
      expect_true(
        file.exists(file.path(outp_dir, sprintf("lh.area.stack%d.%s.mgh", k, stat))),
        info = paste(k, stat))
    }
  }
  for (stat in FASTLMM_FIT_STATS) {
    expect_true(file.exists(file.path(outp_dir, paste0("lh.area.", stat, ".mgh"))),
                info = stat)
  }
})


test_that("the federated estimates and FDR map are internally consistent", {

  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  res <- suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites, formula = fed_formula, inpt_dir = work,
    outp_dir = outp_dir, hemi = "lh", fs_template = FED_TEMPLATE,
    mtc = "fdr", verbose = FALSE))

  # Vertices that were actually fitted: `mfit` starts at NA, so a finite
  # variance marks a real fit (which is the point of initialising it to NA
  # rather than 0 - a zero variance is a legitimate estimate)
  fitted <- which(is.finite(res$mfit[1, ]))
  # All of the frontal-pole vertices the fixture simulates
  expect_equal(length(fitted), 272L)

  # Variance components are non-negative and finite where fitted.
  # NOTE: row order is `FASTLMM_FIT_STATS`, i.e. lambda, icc, sigma2, tau2, aic.
  # lambda and tau2 are legitimately 0 when the random effect is absent; only
  # the residual variance has to be strictly positive.
  expect_true(all(res$mfit[1, fitted] >= 0))       # lambda
  expect_true(all(res$mfit[3, fitted] > 0))        # sigma2
  expect_true(all(res$mfit[4, fitted] >= 0))       # tau2

  # Estimates and p-values are usable
  expect_true(all(is.finite(res$coef[, fitted])))
  expect_true(all(res$se[, fitted] > 0))
  p <- res$p[2, fitted]
  expect_true(all(p >= 0 & p <= 1))

  # Benjamini-Hochberg can only ever raise a p-value
  fdr <- load_mgh(file.path(outp_dir, "lh.area.stack2.fdr.mgh"))[fitted]
  expect_true(all(fdr >= p - 1e-6))

  # Unfitted vertices keep their initial values, so they stay distinguishable
  unfitted <- setdiff(seq_len(count_vertices(FED_TEMPLATE)), fitted)
  expect_true(all(is.na(res$mfit[1, unfitted])))
  expect_true(all(res$p[2, unfitted] == 1))
})


test_that("run_vw_fed_aggr refuses the corrections it cannot compute", {

  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  aggr <- function(mtc, ...) {
    suppressMessages(run_vw_fed_aggr(
      site_names = fed_sites, formula = fed_formula, inpt_dir = work,
      outp_dir = outp_dir, hemi = "lh", fs_template = FED_TEMPLATE,
      mtc = mtc, ..., verbose = FALSE))
  }

  # Cluster-wise correction needs the residual smoothness, and nothing here can
  # estimate one: it has to be supplied through `fwhm`
  for (m in c("mcz", "rft")) {
    expect_error(aggr(m), regexp = "needs `fwhm`")
    expect_error(aggr(m), regexp = "summary statistics")
  }

  # ... and the message says what to do instead
  expect_error(aggr("rft"), regexp = "fdr")

  # A supplied smoothness is still range-checked, before any fitting starts
  expect_error(aggr("rft", fwhm = 99), regexp = "between")

  # TFCE is refused whatever is supplied, because there is nothing to permute
  # at any price. That is a different refusal from "too expensive", and the
  # message has to say so: this pipeline *is* solved in closed form.
  expect_error(aggr("tfce"), regexp = "not available in")
  expect_error(aggr("tfce", fwhm = 8), regexp = "nothing to permute")

  expect_error(aggr("bogus"), regexp = "Unknown multiple testing correction")
})


test_that("run_vw_fed_aggr corrects clusters from a supplied smoothness", {

  skip_if_no_freesurfer()

  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  # `rft` rather than `mcz`: it needs no Monte Carlo simulation tables, so this
  # does not depend on which ones the local FreeSurfer install ships
  res <- suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites, formula = fed_formula, inpt_dir = work,
    outp_dir = outp_dir, hemi = "lh", fs_template = FED_TEMPLATE,
    mtc = c("fdr", "rft"), fwhm = 8, verbose = FALSE))

  # The cluster container is added to the returned results ...
  expect_true(MTC_CLUST_NAMES[["rft"]] %in% names(res))

  # ... and the smoothness is recorded as *supplied*, since a reader cannot
  # tell from the payloads where it came from
  summ <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_equal(summ$fwhm_source, "supplied by caller")
  expect_true("rft" %in% unlist(summ$multiple_testing_correction))
})


test_that("the refinement setting reaches the federated solver", {

  work <- stage_payloads()

  lam <- function(rounds) {
    outp_dir <- withr::local_tempdir()
    res <- suppressMessages(run_vw_fed_aggr(
      site_names = fed_sites, formula = fed_formula, inpt_dir = work,
      outp_dir = outp_dir, hemi = "lh", fs_template = FED_TEMPLATE,
      mtc = "fdr", lambda_search = list(n_refine_rounds = rounds),
      verbose = FALSE))
    fitted <- which(is.finite(res$mfit[1, ]))
    res$mfit[1, fitted]                              # lambda, reported directly
  }

  # Both must run and give a usable variance ratio; refining can only move it
  # off the grid, never make it invalid
  expect_true(all(is.finite(lam(0L))))
  expect_true(all(is.finite(lam(2L))))
  expect_true(all(lam(2L) >= 0))
})


test_that("the federated aggregator reports the same statistics as run_vw_fastlmm", {

  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  res <- suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites, formula = fed_formula, inpt_dir = work,
    outp_dir = outp_dir, hemi = "lh", fs_template = FED_TEMPLATE,
    mtc = "fdr", verbose = FALSE))

  # Same model, same solver, so the same five statistics rather than a
  # separate, driftable list
  expect_equal(nrow(res$mfit), length(FASTLMM_FIT_STATS))

  for (stat in FASTLMM_FIT_STATS) {
    expect_true(file.exists(file.path(outp_dir, paste0("lh.area.", stat, ".mgh"))),
                info = stat)
  }

  fitted <- which(is.finite(res$mfit[1, ]))
  lambda <- res$mfit[1, fitted]
  icc <- res$mfit[2, fitted]

  # Internally consistent (single precision storage, hence the tolerance)
  expect_equal(icc, lambda / (1 + lambda), tolerance = 1e-6)
  expect_true(all(lambda >= 0))
  expect_true(all(icc >= 0 & icc <= 1))
  expect_true(all(res$mfit[3, fitted] > 0))        # sigma2
  expect_true(all(is.finite(res$mfit[5, fitted]))) # aic
})


test_that("fit_chunk_fed matches fit_chunk_fastlmm on the same model", {

  # The federated solver groups by site and the fast LMM by participant, but
  # the algebra is shared. Given the same data they must agree.
  set.seed(5)
  K <- 6
  n_k <- c(40, 55, 33, 48, 29, 61)
  site <- rep(seq_len(K), times = n_k)
  n <- length(site)

  dat <- data.frame(site = factor(site), age = rnorm(n), sex = rbinom(n, 1, .5))
  u <- rnorm(K, 0, .7)
  dat$y <- 1 + .4 * dat$age - .3 * dat$sex + u[site] + rnorm(n)

  # fast LMM, sites as the grouping factor
  tmpl <- precompile_fastlmm(y ~ age + sex + (1 | site), list(dat), verbose = FALSE)
  fast <- fit_chunk_fastlmm(cbind(dat$y), tmpl)

  # federated, the same model via per-site sufficient statistics
  X <- stats::model.matrix(~ age + sex, dat)
  p <- ncol(X)
  Y <- cbind(dat$y)
  per_site <- function(f) lapply(seq_len(K), function(k) f(site == k))

  X1 <- per_site(function(i) matrix(colSums(X[i, , drop = FALSE]), p, 1))
  XtY <- per_site(function(i) crossprod(X[i, , drop = FALSE], Y[i, , drop = FALSE]))
  sumY <- per_site(function(i) colSums(Y[i, , drop = FALSE]))
  YtY <- per_site(function(i) colSums(Y[i, , drop = FALSE]^2))

  XtX <- crossprod(X)
  G <- do.call(cbind, X1)
  prof <- Filter(Negate(is.null), lapply(check_lambda_grid(NULL), function(l) {
    verywise:::compute_lambda_profile(l, XtX = XtX, G = G, n_per_group = n_k)
  }))

  fed <- fit_chunk_fed(prof, X1, XtY, sumY, YtY, n_terms = p, chunk_size = 1,
                    n_sites = K, REML = TRUE, df = n - p,
                    XtX = XtX, n_per_group = n_k)

  expect_equal(as.numeric(fed$coef[, 1]), as.numeric(fast$coef[, 1]),
               tolerance = 1e-10)
  expect_equal(as.numeric(fed$se[, 1]), as.numeric(fast$se[, 1]),
               tolerance = 1e-10)
  expect_equal(as.numeric(fed$mfit[, 1]), as.numeric(fast$mfit[, 1]),
               tolerance = 1e-8)
})


test_that("run_vw_fed_aggr writes a model summary", {

  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites, formula = fed_formula, inpt_dir = work,
    outp_dir = outp_dir, hemi = "lh", fs_template = FED_TEMPLATE,
    mtc = "fdr", verbose = FALSE))

  smry_file <- file.path(outp_dir, "lh.area.model.summary.yml")
  expect_true(file.exists(smry_file))

  smry <- yaml::read_yaml(smry_file)

  expect_equal(smry$model_type, "distributed linear mixed model")
  expect_equal(smry$n_sites, length(fed_sites))
  expect_equal(smry$multiple_testing_correction, "fdr")

  # Who contributed what: the aggregator is the only place this is known, and
  # the payloads are usually discarded afterwards
  expect_named(smry$sites, fed_sites)
  expect_equal(smry$n_observations, sum(unlist(smry$sites)))

  # A version mismatch between sites stays visible after the fact
  expect_named(smry$site_verywise_version, fed_sites)

  # The fit statistics are recorded even though the run was silent -- the
  # summarisers must compute regardless of `verbose`
  expect_named(smry$model_fit, c(FASTLMM_FIT_STATS, "n_zero_random_variance"))
  expect_true(all(vapply(smry$model_fit[FASTLMM_FIT_STATS],
                         function(x) is.finite(x$median), logical(1))))
})


test_that("the search settings reach the parallel workers", {

  # `lambda_search` is read *inside* the foreach loop, so it has to cross the
  # worker boundary. It used to be a pair of plain numerics; a classed list
  # that failed to export would surface here as an error or as unfitted
  # vertices, not as a wrong number.
  work <- stage_payloads()
  outp_dir <- withr::local_tempdir()

  res <- suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites,
    formula = fed_formula,
    inpt_dir = work,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = FED_TEMPLATE,
    mtc = "fdr",
    n_cores = 2,
    lambda_search = list(n_refine_rounds = 2L),
    verbose = FALSE))

  fitted <- which(is.finite(res$mfit[1, ]))

  expect_gt(length(fitted), 0)
  expect_true(all(is.finite(res$coef[, fitted])))
  expect_true(all(res$mfit[1, fitted] >= 0))
})

test_that("run_vw_fed_aggr writes next to the payloads by default and leaves unfitted vertices NA", {
  work <- stage_payloads()

  res <- suppressMessages(run_vw_fed_aggr(
    site_names = fed_sites, formula = fed_formula, inpt_dir = work,
    hemi = "lh", fs_template = FED_TEMPLATE, mtc = "fdr", verbose = FALSE))

  expect_true(file.exists(file.path(work, "lh.area.stack1.coef.mgh")))

  coef <- load_mgh(file.path(work, "lh.area.stack1.coef.mgh"))
  fitted <- is.finite(res$mfit[1, ])
  expect_all_true(is.finite(coef[fitted]))
  expect_all_true(is.na(coef[!fitted]))
})
