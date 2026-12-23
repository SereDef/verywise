# ── vw_diff() ─────────────────────────────────────────────────────────────────

test_that("vw_diff(a, b) is the same as one hemisphere at a time", {
  root <- local_fake_project()
  aic <- get_maps(root, "aic", model = c("m1", "m2"), measure = "area")

  d <- vw_diff(aic$m1, aic$m2, verbose = FALSE)
  d2 <- vw_diff(
    lh_a = aic$m1$lh,
    lh_b = aic$m2$lh,
    rh_a = aic$m1$rh,
    rh_b = aic$m2$rh,
    verbose = FALSE
  )
  expect_identical(d, d2)
  expect_identical(d$lh, rep(-3, 642))

  # Vectors, and a single map
  v <- vw_diff(
    list(lh = 1:3, rh = 4:6),
    list(lh = 3:1, rh = 6:4),
    verbose = FALSE
  )
  expect_identical(v, list(lh = c(-2L, 0L, 2L), rh = c(-2L, 0L, 2L)))
  expect_identical(vw_diff(1:3, 3:1, verbose = FALSE)$lh, c(-2L, 0L, 2L))
  expect_identical(
    vw_diff(aic$m1$rh, aic$m2$rh, verbose = FALSE)$rh,
    rep(-3, 642)
  )

  expect_snapshot(error = TRUE, vw_diff(1:3, 3:1, lh_a = 1:3))
})

# ── vw_corr() ─────────────────────────────────────────────────────────────────

test_that("vw_corr is the correlation over the cortex vertices", {
  root <- local_fake_project()
  b <- get_maps(
    root,
    "coef",
    term = "age",
    model = c("m1", "m2"),
    measure = "area"
  )
  r <- vw_corr(b$`m1/age`, b$`m2/age`, verbose = FALSE)

  ref <- vapply(
    c("lh", "rh"),
    \(h) {
      x <- load_mgh(b$`m1/age`[[h]])
      y <- load_mgh(b$`m2/age`[[h]])
      m <- get_fdr_mask(h, "fsaverage3", 642)
      stats::cor(x[m], y[m])
    },
    numeric(1)
  )
  expect_equal(r[c("lh", "rh")], ref)
  expect_named(r, c("lh", "rh", "both"))
  expect_identical(
    attr(r, "n")[["both"]],
    sum(attr(r, "n")[c("lh", "rh")])
  )

  s <- vw_corr(b$`m1/age`, b$`m2/age`, method = "spearman", verbose = FALSE)
  x <- load_mgh(b$`m1/age`$lh)
  y <- load_mgh(b$`m2/age`$lh)
  m <- get_fdr_mask("lh", "fsaverage3", 642)
  expect_equal(s[["lh"]], stats::cor(x[m], y[m], method = "spearman"))

  # From vectors, as a list
  expect_equal(
    vw_corr(list(lh = x), list(lh = y), verbose = FALSE)[["lh"]],
    r[["lh"]]
  )
  # One hemisphere only: "both" is that hemisphere
  one <- vw_corr(b$`m1/age`$rh, b$`m2/age`$rh, verbose = FALSE)
  expect_identical(one[["both"]], one[["rh"]])
  expect_identical(one[["lh"]], NA_real_)
})

test_that("vw_corr ignores non-finite vertices and needs a hemisphere", {
  x <- c(1, 2, NA, 4, 5)
  y <- c(2, 4, 6, Inf, 10)
  r <- vw_corr(x, y, mask = "none", verbose = FALSE)
  expect_equal(r[["lh"]], 1)
  expect_identical(attr(r, "n")[["lh"]], 3L)

  expect_snapshot(error = TRUE, vw_corr(x, y))
  expect_snapshot(vw_corr(x, y, mask = "none", label_a = "x", label_b = "y"))
})

# ── vw_overlap() ──────────────────────────────────────────────────────────────

test_that("vw_overlap counts the shared cluster vertices", {
  a <- list(lh = c(1, 1, 1, 0, 0, 0), rh = c(0, 0, 0, 0, 0, 0))
  b <- list(lh = c(0, 2, 2, 2, 0, 0), rh = c(0, 0, 0, 0, 0, 0))
  o <- vw_overlap(a, b, verbose = FALSE)

  expect_equal(o[["lh"]], 2 * 2 / (3 + 3))
  expect_identical(o[["rh"]], NA_real_)
  expect_equal(o[["both"]], o[["lh"]])
  expect_equal(attr(o, "jaccard")[["lh"]], 2 / 4)
  expect_identical(
    attr(o, "counts"),
    matrix(
      c(3, 3, 2, 0, 0, 0, 3, 3, 2),
      nrow = 3,
      byrow = TRUE,
      dimnames = list(c("lh", "rh", "both"), c("a", "b", "both"))
    )
  )

  # Cluster maps from files, and logical masks
  root <- local_fake_project()
  cl <- get_maps(
    root,
    "mcz.clusters",
    term = "age",
    model = c("m1", "m2"),
    measure = "area"
  )
  o <- vw_overlap(cl$`m1/age`, cl$`m2/age`, verbose = FALSE)
  expect_equal(as.numeric(o), rep(2 * 40 / 100, 3))
  expect_equal(
    vw_overlap(c(TRUE, TRUE, FALSE), c(TRUE, FALSE, FALSE), verbose = FALSE)[[
      "lh"
    ]],
    2 / 3
  )
  expect_snapshot(vw_overlap(a, b, label_a = "m1", label_b = "m2"))
})

# ── compare_fit() ─────────────────────────────────────────────────────────────

test_that("compare_fit summarises the AIC difference with default cutoffs", {
  root <- local_fake_project()
  expect_snapshot(
    cf <- compare_fit(root, model = c("m1", "m2"), measure = "area")
  )

  expect_identical(unique(cf$hemi), c("lh", "rh", "both"))
  expect_identical(unique(cf$cutoff), c(0, 2))
  expect_identical(cf$n_vertices[cf$hemi == "both"], c(1284L, 1284L))
  expect_identical(unique(cf$median_diff), -3)
  expect_identical(unique(cf$pct_a_lower), 100)
  expect_identical(unique(cf$pct_a_higher), 0)
})

test_that("compare_fit takes other maps and cutoffs", {
  root <- local_fake_project()
  # Both are REML fits with different fixed effects: that warning is tested
  # below
  cf <- suppressWarnings(compare_fit(
    root,
    model = c("m1", "fast"),
    measure = "area",
    hemi = "lh",
    cutoffs = c(0.5, 5),
    verbose = FALSE
  ))
  expect_identical(cf$cutoff, c(0, 0.5, 5))
  expect_identical(cf$pct_a_higher, c(100, 100, 0))

  expect_snapshot(
    error = TRUE,
    compare_fit(root, model = c("m1", "m2"), measure = "area", map = "r2c")
  )
})

test_that("compare_fit warns when REML AICs compare different fixed effects", {
  root <- local_fake_project()

  # m1 (REML) against m2 (lm, ML)
  expect_snapshot(
    invisible(compare_fit(root, c("m1", "m2"), "area", verbose = FALSE))
  )

  # Two REML fits with different fixed effects
  expect_snapshot(
    invisible(compare_fit(
      root,
      c("m1", "fast"),
      "area",
      hemi = "lh",
      verbose = FALSE
    ))
  )
})

test_that("compare_fit warns when the models saw different observations", {
  root <- local_fake_project()
  yml <- file.path(root, "fast", "lh.area.model.summary.yml")
  y <- yaml::read_yaml(yml)
  y$n_observations <- 150L
  yaml::write_yaml(y, yml)

  expect_snapshot(
    invisible(compare_fit(
      root,
      c("m1", "fast"),
      "area",
      hemi = "lh",
      verbose = FALSE
    ))
  )
})

test_that("compare_fit skips what old summaries did not record", {
  root <- local_fake_project()
  yml <- file.path(root, "fast", "lh.area.model.summary.yml")
  y <- yaml::read_yaml(yml)
  y$n_observations <- NULL
  y$REML <- NULL
  yaml::write_yaml(y, yml)

  # No number of observations to compare; and without a REML field, a mixed
  # model is taken to be fit by REML (its default), so the warning is about
  # the fixed effects, not about REML against ML
  expect_snapshot(
    invisible(compare_fit(
      root,
      c("m1", "fast"),
      "area",
      hemi = "lh",
      verbose = FALSE
    ))
  )
})

# ── vw_contrast() ─────────────────────────────────────────────────────────────

test_that("vw_contrast uses the saved covariance", {
  root <- local_fake_project()
  con <- vw_contrast(
    root,
    model = "m1",
    term = c("age", "sex"),
    measure = "area",
    verbose = FALSE
  )

  b <- get_maps(
    root,
    "coef",
    model = "m1",
    term = c("age", "sex"),
    measure = "area"
  )
  est <- load_mgh(b$`m1/age`$lh) - load_mgh(b$`m1/sex`$lh)
  se <- sqrt(0.1^2 + 0.1^2 - 2 * 0.001)

  expect_named(con, c("estimate", "se", "t", "p", "q"))
  expect_equal(con$estimate$lh, est)
  expect_equal(con$se$lh, rep(se, 642), tolerance = 1e-6)
  expect_equal(
    con$p$lh,
    2 * stats::pt(-abs(est / se), df = 196),
    tolerance = 1e-6
  )
  m <- get_fdr_mask("lh", "fsaverage3", 642)
  expect_equal(con$q$lh[m], stats::p.adjust(con$p$lh[m], "BH"))
  expect_identical(unique(con$q$lh[!m]), 1)

  one <- vw_contrast(
    root,
    model = "m1",
    term = c("age", "sex"),
    measure = "area",
    hemi = "rh",
    fdr = FALSE,
    verbose = FALSE
  )
  expect_named(one, c("estimate", "se", "t", "p"))
  expect_null(one$t$lh)
})

test_that("vw_contrast errors without the right covariance", {
  root <- local_fake_project()
  expect_snapshot(error = TRUE, {
    vw_contrast(
      root,
      model = "m1",
      term = c("age", "(Intercept)"),
      measure = "area"
    )
  })
  expect_snapshot(error = TRUE, {
    vw_contrast(root, model = "m2", term = c("age", "sex"), measure = "area")
  })
  expect_snapshot(
    error = TRUE,
    vw_contrast(root, term = c("age", "sex"), measure = "area"),
    transform = \(x) gsub(root, "<root>", x, fixed = TRUE)
  )
})

test_that("parse_cov_terms reads names and the stack numbers of old runs", {
  root <- local_fake_project()
  d <- file.path(root, "main", "m1")
  expect_identical(parse_cov_terms(c("age", "sex"), d), c("age", "sex"))
  expect_identical(parse_cov_terms("2and3", d), c("age", "sex"))
  expect_identical(parse_cov_terms("", d), character())
  expect_identical(parse_cov_terms(NULL, d), character())
})

test_that("contrast_df takes the residual df", {
  expect_identical(contrast_df(list(residual_df = 50L)), 50)
  expect_identical(
    contrast_df(list(residual_df = 50L, pvalue_method = "t-as-z")),
    Inf
  )
  expect_identical(contrast_df(list()), Inf)
})

test_that("vw_contrast matches a per-vertex lm contrast", {
  fs_home <- skip_if_no_freesurfer()
  fs3_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(fs3_dir, "phenotype.csv"))
  outp_dir <- withr::local_tempdir()

  run_vw_lm(
    formula = vw_area ~ sex + age + wisdom,
    pheno = pheno,
    subj_dir = fs3_dir,
    outp_dir = outp_dir,
    hemi = "lh",
    fs_template = "fsaverage3",
    mtc = "fdr",
    save_cov = c("age", "wisdom"),
    seed = 42,
    n_cores = 1,
    FS_HOME = fs_home,
    verbose = FALSE
  )

  smry <- yaml::read_yaml(file.path(outp_dir, "lh.area.model.summary.yml"))
  expect_identical(smry$pipeline, "run_vw_lm")
  expect_identical(smry$covariance_between_terms, c("age", "wisdom"))

  con <- vw_contrast(
    outp_dir,
    term = c("age", "wisdom"),
    measure = "area",
    hemi = "lh",
    verbose = FALSE
  )

  ss <- build_supersubject(
    subj_dir = fs3_dir,
    folder_ids = pheno$folder_id,
    supsubj_dir = withr::local_tempdir(),
    measure = "area",
    hemi = "lh",
    fs_template = "fsaverage3",
    n_cores = 1,
    save_rds = FALSE,
    verbose = FALSE
  )
  verts <- which(is.finite(con$t$lh))
  expect_gt(length(verts), 0)
  for (v in verts) {
    d <- pheno
    d$y <- ss[, v]
    fit <- stats::lm(y ~ sex + age + wisdom, data = d)
    k <- c(0, 0, 1, -1)
    est <- sum(k * stats::coef(fit))
    se <- sqrt(drop(t(k) %*% stats::vcov(fit) %*% k))
    expect_equal(con$estimate$lh[v], est, tolerance = 1e-5)
    expect_equal(con$se$lh[v], se, tolerance = 1e-5)
    expect_equal(
      con$p$lh[v],
      2 * stats::pt(-abs(est / se), df = stats::df.residual(fit)),
      tolerance = 1e-5
    )
  }
})
