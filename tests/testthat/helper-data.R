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
  write_map("tfce_p", sig(7, 0.001))
  write_map("maxt_p", sig(11, 0.01))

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

# Sandwich variance of a weighted least squares fit, written out in base R
ref_sandwich <- function(X, y, w = rep(1, length(y)), cluster = NULL) {
  n <- nrow(X)
  p <- ncol(X)
  bread <- solve(crossprod(X, w * X))
  e <- drop(y - X %*% (bread %*% crossprod(X, w * y)))
  u <- X * (w * e)
  if (!is.null(cluster)) {
    u <- rowsum(u, cluster)
    G <- nrow(u)
    adj <- G / (G - 1) * (n - 1) / (n - p)
  } else {
    adj <- n / (n - p)
  }
  adj * bread %*% crossprod(u) %*% bread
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
  list(coef = f$beta, se = sqrt(diag(V)), sigma2 = f$sigma2)
}
