# NOTE: the RNG *kind* is pinned, not just the seed. `prepare_session()`
# switches the session to "L'Ecuyer-CMRG" for reproducible parallel streams, and
# that is global: once any test has run a `run_*` pipeline, `set.seed(seed)`
# alone draws a different dataset here. Pinning makes these fixtures independent
# of which test files ran first.
make_long <- function(n_sub = 20, n_per = 3, seed = 1, tau = 0.8, sigma = 1) {
  withr::with_seed(seed, .rng_kind = "Mersenne-Twister", {
    id <- rep(seq_len(n_sub), each = n_per)
    n <- length(id)
    u <- rnorm(n_sub, 0, tau)
    data.frame(
      id = paste0("sub-", id), # deliberately not 1..K integers
      age = rnorm(n),
      sex = rbinom(n, 1, 0.5),
      y = 1 + 0.4 * rnorm(n) + u[id] + rnorm(n, 0, sigma)
    )
  })
}

make_bx_data <- function(n = 150, k = 20, seed = 1) {
  withr::local_seed(seed, .rng_kind = "Mersenne-Twister")

  pheno <- data.frame(
    age = stats::rnorm(n),
    sex = factor(sample(c("F", "M"), n, replace = TRUE)),
    w = stats::runif(n, 0.5, 2)
  )

  Y <- matrix(stats::rnorm(n * k), n, k)

  pheno$bmi <- stats::rnorm(n) + 0.5 * Y[, 1] + 0.3 * pheno$age

  list(pheno = pheno, Y = Y)
}

make_lm_data <- function(n = 120, k = 5, seed = 3108) {
  set.seed(seed)
  pheno <- data.frame(
    age = stats::rnorm(n),
    sex = factor(sample(c("Male", "Female"), n, replace = TRUE)),
    w = stats::runif(n, 0.5, 2)
  )
  # k "vertices", a couple of which are related to age
  Y <- matrix(stats::rnorm(n * k), nrow = n, ncol = k) +
    pheno$age %o% seq(-1, 1, length.out = k)

  list(pheno = pheno, Y = Y, n = n, k = k)
}

# A result directory holding one planted "significant" set per correction, each
# of a different size, so a mask can be traced back to the file it came from.
local_fake_result_dir <- function(n = 642, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)

  write_map <- function(what, values) {
    write_mgh(
      as_mgh(values),
      file.path(dir, paste("lh", "area", "stack1", what, "mgh", sep = "."))
    )
  }

  withr::local_seed(3108)

  # Significant vertices are always the first k, non-significant are safely
  # above any threshold used below
  sig <- function(k, value) c(rep(value, k), rep(0.9, n - k))

  write_map("coef", rnorm(n))
  write_map("p", sig(3, 0.001))
  write_map("fdr", sig(5, 0.01))
  write_map("tfce.p", sig(7, 0.001))
  write_map("maxt.p", sig(11, 0.01))

  # Cluster labels, as `mri_surfcluster --ocn` writes them: 0 outside, a
  # positive integer label inside
  write_mgh(
    as_mgh(c(rep(1L, 13), rep(0L, n - 13))),
    file.path(dir, "lh.area.stack1.cache.th30.abs.sig.ocn.mgh")
  )
  write_mgh(
    as_mgh(c(rep(1L, 17), rep(0L, n - 17))),
    file.path(dir, "lh.area.stack1.grf.th30.abs.sig.ocn.mgh")
  )

  dir
}

# Run the local step for every site and stage the shareable payloads
local_fed_payloads <- function(
  formula = vw_area ~ sex + age,
  sites = c("site1", "site2", "site3"),
  env = parent.frame()
) {
  fed_dir <- test_path("fixtures", "fed")
  work <- withr::local_tempdir(.local_envir = env)
  for (site in sites) {
    suppressWarnings(suppressMessages(run_vw_fed_local(
      site_name = site,
      formula = formula,
      pheno = file.path(fed_dir, site, "phenotype.csv"),
      subj_dir = file.path(fed_dir, site),
      outp_dir = work,
      fs_template = "fsaverage",
      verbose = FALSE
    )))
    compress_local(outp_dir = work, site_name = site)
  }
  work
}

# Build a design through the real `precompile_lm()` code path
make_perm_template <- function(n, p, m = 1L, weighted = FALSE, seed = 1) {
  # Pin the RNG *kind* as well as the seed: `prepare_session()` switches the
  # session to "L'Ecuyer-CMRG" globally, so a pipeline test running first would
  # otherwise change the data drawn here.
  withr::local_seed(seed, .rng_kind = "Mersenne-Twister")

  dat <- data.frame(y = rnorm(n))
  # NOTE: paste0("x", integer(0)) is "x", not character(0)
  preds <- if (p > 1L) paste0("x", seq_len(p - 1L)) else character(0)
  for (nm in preds) {
    dat[[nm]] <- rnorm(n)
  }
  dat$wt <- if (weighted) rexp(n) + 0.5 else 1

  fml <- stats::as.formula(
    if (length(preds)) paste("y ~", paste(preds, collapse = " + ")) else "y ~ 1"
  )

  data_list <- lapply(seq_len(m), function(i) {
    d <- dat
    # Imputed datasets differ slightly, but share the (complete) missing pattern
    if (i > 1L) {
      for (nm in preds) {
        d[[nm]] <- d[[nm]] + rnorm(n, 0, 0.1)
      }
    }
    d
  })

  precompile_lm(fml, data_list, weights = "wt", verbose = FALSE)
}

make_out_stats_with_cov <- function(cov_vals) {
  list(
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(1, 2, 3),
        se = rep(0.5, 3)
      ),
      cov = cov_vals[1],
      resid = c(1, 2, 3),
      model_fit = c(0, 1.5, 0, 0.1, 0.1),
      warning = character(0)
    ),
    list(
      stats = data.frame(
        term = c("(intercept)", "x1", "x2"),
        qhat = c(0.9, 2.1, 3.4),
        se = rep(0.6, 3)
      ),
      cov = cov_vals[2],
      resid = c(2, 3, 4),
      model_fit = c(1, 3, 0.1, 0.4, 0.5),
      warning = character(0)
    )
  )
}

# Build the fsaverage3 fixture super-subject (saved as .rds/.bk) in a temporary
# directory that is removed when `env` ends. Returns that directory.
local_fs3_supersubject <- function(
  measure = "area",
  hemi = "lh",
  env = parent.frame()
) {
  subj_dir <- test_path("fixtures", "fs3")
  supsubj_dir <- withr::local_tempdir(.local_envir = env)
  build_supersubject(
    subj_dir = subj_dir,
    folder_ids = read.csv(file.path(subj_dir, "phenotype.csv"))$folder_id,
    supsubj_dir = supsubj_dir,
    measure = measure,
    hemi = hemi,
    fs_template = "fsaverage3",
    n_cores = 1,
    save_rds = TRUE,
    verbose = FALSE
  )
  supsubj_dir
}

# HC1 sandwich variance of a weighted least squares fit, written out in base R
ref_sandwich <- function(X, y, w = rep(1, length(y))) {
  n <- nrow(X)
  p <- ncol(X)
  bread <- solve(crossprod(X, w * X))
  e <- drop(y - X %*% (bread %*% crossprod(X, w * y)))
  u <- X * (w * e)
  n / (n - p) * bread %*% crossprod(u) %*% bread
}

# Weighted (level-2) pseudo-likelihood fit of a random-intercept model, done
# densely, group by group, with a direct optimisation over log(lambda): the
# reference for `fit_chunk_fastlmm()` with weights. `w` is one weight per
# observation, constant within `id`. Returns the coefficients, the
# cluster-robust standard errors (with the K / (K - 1) factor) and sigma^2.
ref_weighted_ri <- function(X, y, id, w) {
  ids <- unique(id)
  K <- length(ids)
  blocks <- lapply(ids, function(g) which(id == g))
  fit_at <- function(lam) {
    A <- 0
    b <- 0
    for (r in blocks) {
      Vi <- diag(length(r)) - lam / (1 + lam * length(r))
      A <- A +
        w[r[1]] * crossprod(X[r, , drop = FALSE], Vi %*% X[r, , drop = FALSE])
      b <- b + w[r[1]] * crossprod(X[r, , drop = FALSE], Vi %*% y[r])
    }
    beta <- solve(A, b)
    Q <- 0
    ld <- 0
    U <- NULL
    for (r in blocks) {
      Vi <- diag(length(r)) - lam / (1 + lam * length(r))
      e <- y[r] - X[r, , drop = FALSE] %*% beta
      Q <- Q + w[r[1]] * sum(e * (Vi %*% e))
      ld <- ld + w[r[1]] * log1p(lam * length(r))
      U <- rbind(U, w[r[1]] * t(crossprod(X[r, , drop = FALSE], Vi %*% e)))
    }
    Nw <- sum(w)
    list(
      beta = drop(beta),
      A = A,
      U = U,
      sigma2 = Q / Nw,
      ll = -0.5 * (Nw * log(Q / Nw) + ld)
    )
  }
  opt <- stats::optimize(
    \(l) fit_at(exp(l))$ll,
    c(-12, 6),
    maximum = TRUE,
    tol = 1e-10
  )
  f <- fit_at(exp(opt$maximum))
  Ai <- solve(f$A)
  V <- Ai %*% crossprod(f$U) %*% Ai * K / (K - 1)
  list(
    coef = f$beta,
    se = sqrt(diag(V)),
    sigma2 = f$sigma2,
    lambda = exp(opt$maximum)
  )
}

# A fake project of three models, as `summarize_results()` and `get_maps()`
# find it: nested folders, both hemispheres, a dotted measure, the same term at
# different stack numbers, and summary files in the three yml layouts.
#   main/m1: run_vw_lmm, 1.4.0 per-term layout (mcz + tfce), REML, cov saved
#   main/m2: run_vw_lm,  1.3.8 layout (results > term > n_clusters)
#   fast:    run_vw_fastlmm, 1.3.10 layout (results > mcz > term) + tfce_results
local_fake_project <- function(n = 642, env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  withr::local_seed(42, .rng_kind = "Mersenne-Twister")

  mk <- function(model, terms) {
    d <- file.path(root, model)
    dir.create(d, recursive = TRUE)
    write.table(
      data.frame(stack_number = seq_along(terms), stack_name = terms),
      file.path(d, "stack_names.txt"),
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    d
  }
  map <- function(d, name, values) {
    write_mgh(as_mgh(values), file.path(d, paste0(name, ".mgh")))
  }
  q <- function(x) list(min = min(x), median = stats::median(x), max = max(x))
  cl <- function(size, extra = list()) {
    c(
      list(
        cluster_id = 1L,
        cluster_size = size,
        cluster_area = size * 0.5,
        cluster_p = 0.001,
        peak_id = 4L,
        peak_ROI = "precuneus",
        min_coef = 0.1,
        median_coef = 0.2,
        max_coef = 0.3
      ),
      extra
    )
  }
  age <- list(lh = rnorm(n), rh = rnorm(n))

  # main/m1 ------------------------------------------------------------------
  d1 <- mk("main/m1", c("(Intercept)", "age", "sex"))
  for (h in c("lh", "rh")) {
    map(d1, paste(h, "area.stack1.coef", sep = "."), rnorm(n))
    map(d1, paste(h, "area.stack2.coef", sep = "."), age[[h]])
    map(d1, paste(h, "area.stack3.coef", sep = "."), rnorm(n))
    for (k in 1:3) {
      map(d1, paste0(h, ".area.stack", k, ".se"), rep(0.1, n))
    }
    map(d1, paste(h, "area.cov", sep = "."), rep(0.001, n))
    map(d1, paste(h, "area.aic", sep = "."), rep(100, n))
    map(d1, paste(h, "area.r2c", sep = "."), rep(0.5, n))
    map(
      d1,
      paste(h, "area.stack2.cache.th30.abs.sig.ocn", sep = "."),
      c(rep(1, 50), rep(0, n - 50))
    )
    map(
      d1,
      paste(h, "area.stack2.tfce.sig.ocn", sep = "."),
      c(rep(1, 40), rep(0, n - 40))
    )
    yaml::write_yaml(
      list(
        pipeline = "run_vw_lmm",
        model = "~ age + sex + (1 | id)",
        n_observations = 200L,
        n_observations_effective = 200L,
        residual_df = 196L,
        REML = TRUE,
        n_vertices = n,
        n_vertices_effective = n - 50L,
        model_fit = list(
          `Singular fits` = list(count = 3L, percent = 1),
          AIC = q(100),
          "Conditional R\u00b2" = q(0.5),
          "Marginal R\u00b2" = q(0.1),
          ICC = list(id = q(0.4))
        ),
        multiple_testing_correction = c("mcz", "tfce"),
        results = list(
          `(Intercept)` = list(coef_summary = q(1), n_mcz_clusters = 0L),
          age = list(
            coef_summary = q(age[[h]]),
            n_mcz_clusters = 1L,
            mcz_cluster_summary = list(cl(50L)),
            n_tfce_clusters = 1L,
            tfce_cluster_summary = list(cl(40L, list(n_maxt_sig = 12L)))
          ),
          sex = list(coef_summary = q(2), n_mcz_clusters = 0L)
        ),
        covariance_between_terms = c("age", "sex")
      ),
      file.path(d1, paste(h, "area.model.summary.yml", sep = ".")),
      column.major = FALSE
    )
  }
  # A dotted measure, left hemisphere only, with no summary file
  map(d1, "lh.w_g.pct.stack2.coef", rnorm(n))

  # main/m2: age is stack 3 here ---------------------------------------------
  d2 <- mk("main/m2", c("(Intercept)", "sex", "age"))
  for (h in c("lh", "rh")) {
    map(
      d2,
      paste(h, "area.stack3.coef", sep = "."),
      age[[h]] + rnorm(n, 0, 0.1)
    )
    map(d2, paste(h, "area.stack2.coef", sep = "."), rnorm(n))
    map(d2, paste(h, "area.aic", sep = "."), rep(103, n))
    map(d2, paste(h, "area.r2", sep = "."), rep(0.3, n))
    map(
      d2,
      paste(h, "area.stack3.cache.th30.abs.sig.ocn", sep = "."),
      c(rep(0, 10), rep(1, 50), rep(0, n - 60))
    )
    yaml::write_yaml(
      list(
        model = "~ sex + age",
        model_type = "linear model",
        n_observations = 200L,
        n_vertices = n,
        n_vertices_effective = n - 50L,
        model_fit = list(
          "R\u00b2" = q(0.3),
          "Adjusted R\u00b2" = q(0.28),
          `Residual SD` = q(1),
          AIC = q(103)
        ),
        results = list(
          sex = list(coef_summary = q(0), n_clusters = 0L),
          age = list(
            coef_summary = q(1),
            n_clusters = 1L,
            cluster_summary = list(cl(50L))
          )
        )
      ),
      file.path(d2, paste(h, "area.model.summary.yml", sep = ".")),
      column.major = FALSE
    )
  }

  # fast ---------------------------------------------------------------------
  d3 <- mk("fast", c("(Intercept)", "age"))
  map(d3, "lh.area.stack2.coef", rnorm(n))
  map(d3, "lh.area.lambda", rep(1, n))
  map(d3, "lh.area.aic", rep(99, n))
  yaml::write_yaml(
    list(
      model = "~ age + (1 | id)",
      model_type = "linear mixed model (closed form)",
      REML = TRUE,
      n_observations = 200L,
      n_vertices = n,
      n_vertices_effective = n,
      model_fit = list(
        lambda = q(1),
        sigma2 = q(2),
        aic = q(99),
        n_zero_random_variance = 6L
      ),
      multiple_testing_correction = "mcz",
      results = list(
        mcz = list(
          age = list(
            n_clusters = 1L,
            coef_summary = q(1),
            cluster_summary = list(cl(64L))
          )
        )
      ),
      tfce_results = list(
        age = list(n_clusters = 0L)
      )
    ),
    file.path(d3, "lh.area.model.summary.yml"),
    column.major = FALSE
  )

  root
}
