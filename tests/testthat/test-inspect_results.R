# ── index_results() ───────────────────────────────────────────────────────────

test_that("index_results finds every map, with its measure and term", {
  root <- local_fake_project()
  idx <- index_results(root)

  expect_setequal(unique(idx$model), c("main/m1", "main/m2", "fast"))
  expect_setequal(unique(idx$measure), c("area", "w_g.pct"))

  # The same term, at a different stack in each model
  age <- idx[idx$term %in% "age" & idx$map == "coef" & idx$hemi == "lh", ]
  expect_setequal(age$stack, c(2L, 3L, 2L))
  expect_setequal(age$model, c("main/m1", "main/m2", "fast"))

  # A dotted measure without a summary file is found from its coefficients
  wg <- idx[idx$measure == "w_g.pct", ]
  expect_identical(wg$term, "age")

  # Model fit maps have no term; cluster maps get a short name
  expect_all_true(is.na(idx$term[idx$map == "aic"]))
  expect_setequal(
    stats::na.omit(unique(idx$alias)),
    c("mcz.clusters", "tfce.clusters")
  )
})

test_that("index_results names a single model folder after itself", {
  root <- local_fake_project()
  idx <- index_results(file.path(root, "fast"))
  expect_identical(unique(idx$model), "fast")
})

test_that("index_results errors on a folder without results", {
  expect_snapshot(
    error = TRUE,
    index_results(withr::local_tempdir()),
    transform = \(x) sub("'.*'", "'<dir>'", x)
  )
})

# ── get_maps() ────────────────────────────────────────────────────────────────

test_that("get_maps returns fit maps named by model", {
  root <- local_fake_project()
  aic <- get_maps(root, "aic", model = c("m1", "m2"), measure = "area")

  expect_named(aic, c("m1", "m2"))
  expect_named(aic$m1, c("lh", "rh"))
  expect_identical(basename(aic$m2$rh), "rh.area.aic.mgh")
  expect_identical(load_mgh(aic$m2$lh), rep(103, 642))
})

test_that("get_maps pairs models and terms element by element", {
  root <- local_fake_project()

  # One term in two models, at different stacks
  b <- get_maps(
    root,
    "coef",
    term = "age",
    model = c("m1", "m2"),
    measure = "area"
  )
  expect_named(b, c("m1/age", "m2/age"))
  expect_identical(basename(b$`m1/age`$lh), "lh.area.stack2.coef.mgh")
  expect_identical(basename(b$`m2/age`$lh), "lh.area.stack3.coef.mgh")

  # Two terms of one model
  b <- get_maps(
    root,
    "coef",
    term = c("age", "sex"),
    model = "m1",
    measure = "area"
  )
  expect_named(b, c("m1/age", "m1/sex"))

  # Element by element
  b <- get_maps(
    root,
    "coef",
    term = c("age", "sex"),
    model = c("m1", "m2"),
    measure = "area"
  )
  expect_named(b, c("m1/age", "m2/sex"))

  # Full paths work as model names too
  b <- get_maps(root, "coef", term = "age", model = "main/m1", measure = "area")
  expect_named(b, "main/m1/age")
})

test_that("get_maps without model or term returns everything there is", {
  root <- local_fake_project()

  aic <- get_maps(root, "aic", measure = "area")
  expect_setequal(names(aic), c("main/m1", "main/m2", "fast"))

  b <- get_maps(root, "coef", term = "age", measure = "area")
  expect_setequal(names(b), c("main/m1/age", "main/m2/age", "fast/age"))
  expect_null(b$`fast/age`$rh)

  b <- get_maps(root, "coef", model = "m1", measure = "area")
  expect_named(b, c("m1/(Intercept)", "m1/age", "m1/sex"))
})

test_that("get_maps finds a hemisphere, cluster maps and dotted measures", {
  root <- local_fake_project()

  b <- get_maps(
    root,
    "coef",
    model = "m1",
    term = "age",
    measure = "w_g.pct",
    hemi = "lh"
  )
  expect_identical(basename(b$`m1/age`$lh), "lh.w_g.pct.stack2.coef.mgh")
  expect_null(b$`m1/age`$rh)

  cl <- get_maps(
    root,
    "mcz.clusters",
    term = "age",
    model = c("m1", "m2"),
    measure = "area"
  )
  expect_identical(
    basename(cl$`m2/age`$lh),
    "lh.area.stack3.cache.th30.abs.sig.ocn.mgh"
  )
  full <- get_maps(
    root,
    "cache.th30.abs.sig.ocn",
    term = "age",
    model = c("m1", "m2"),
    measure = "area"
  )
  expect_identical(full, cl)
})

test_that("get_maps leaves out, with a message, what does not exist", {
  root <- local_fake_project()
  expect_snapshot(
    b <- get_maps(
      root,
      "aic",
      model = c("m1", "m2", "fast"),
      measure = "area",
      hemi = "rh"
    )
  )
  expect_named(b, c("m1", "m2"))
})

test_that("get_maps errors helpfully", {
  root <- local_fake_project()
  scrub <- \(x) gsub(root, "<root>", x, fixed = TRUE)

  expect_snapshot(error = TRUE, transform = scrub, {
    get_maps(root, "foo", measure = "area")
  })
  expect_snapshot(error = TRUE, transform = scrub, {
    get_maps(root, "aic", measure = "volume")
  })
  expect_snapshot(error = TRUE, transform = scrub, {
    get_maps(root, "aic", model = "m3", measure = "area")
  })
  expect_snapshot(error = TRUE, transform = scrub, {
    get_maps(
      root,
      "coef",
      model = c("m1", "m2", "fast"),
      term = c("a", "b"),
      measure = "area"
    )
  })
  expect_snapshot(error = TRUE, transform = scrub, {
    get_maps(root, "aic")
  })
})

# ── parse_summary_results() ───────────────────────────────────────────────────

test_that("parse_summary_results reads every yml layout as the per-term one", {
  root <- local_fake_project()
  read <- \(m) yaml::read_yaml(file.path(root, m, "lh.area.model.summary.yml"))

  new <- parse_summary_results(read("main/m1"))
  expect_identical(new$age$n_mcz_clusters, 1L)
  expect_identical(new$age$n_tfce_clusters, 1L)
  expect_null(new$sex$n_tfce_clusters)

  # 1.3.8: Monte Carlo clusters under the term
  old <- parse_summary_results(read("main/m2"))
  expect_named(
    old$age,
    c("coef_summary", "n_mcz_clusters", "mcz_cluster_summary")
  )
  expect_identical(old$age$mcz_cluster_summary[[1]]$cluster_size, 50L)

  # 1.3.10: by method, and TFCE separately
  by_method <- parse_summary_results(read("fast"))
  expect_identical(by_method$age$n_mcz_clusters, 1L)
  expect_identical(by_method$age$n_tfce_clusters, 0L)
  expect_identical(by_method$age$coef_summary$median, 1)
})

test_that("infer_pipeline tells old summaries apart", {
  expect_identical(infer_pipeline(list(pipeline = "run_vw_lmm")), "run_vw_lmm")
  expect_identical(
    infer_pipeline(list(model_type = "linear model")),
    "run_vw_lm"
  )
  expect_identical(
    infer_pipeline(list(model_type = "linear mixed model (closed form)")),
    "run_vw_fastlmm"
  )
  expect_identical(infer_pipeline(list(), kind = "meta"), "run_vw_meta")
  expect_identical(
    infer_pipeline(list(model_fit = list("Singular fits" = 1))),
    "run_vw_lmm / run_vw_slowlmm"
  )
})

# ── summarize_results() ───────────────────────────────────────────────────────

test_that("summarize_results prints an overview of every model", {
  root <- local_fake_project()
  withr::local_options(width = 100)
  expect_snapshot(
    smry <- summarize_results(root),
    transform = \(x) gsub(root, "<root>", x, fixed = TRUE)
  )
})

test_that("summarize_results prints a correction that found no clusters", {
  root <- local_fake_project()
  yml <- file.path(root, "main", "m1", "lh.area.model.summary.yml")
  y <- yaml::read_yaml(yml)
  y$results$age$n_mcz_clusters <- 0L
  y$results$age$mcz_cluster_summary <- NULL
  y$results$age$n_tfce_clusters <- 0L
  y$results$age$tfce_cluster_summary <- NULL
  yaml::write_yaml(y, yml)

  expect_snapshot(
    summarize_results(root, model = "m1", hemi = "lh"),
    transform = \(x) gsub(root, "<root>", x, fixed = TRUE)
  )
})

test_that("summarize_results returns the models, clusters and fit as tables", {
  root <- local_fake_project()
  smry <- summarize_results(root, verbose = FALSE)

  expect_named(smry, c("models", "clusters", "fit"))
  expect_identical(nrow(smry$models), 5L)
  expect_setequal(
    smry$models$pipeline,
    c("run_vw_lmm", "run_vw_lm", "run_vw_fastlmm")
  )

  cl <- smry$clusters
  expect_setequal(unique(cl$method), c("mcz", "tfce"))
  tfce <- cl[cl$method == "tfce", ]
  expect_identical(tfce$n_maxt_sig, c(12L, 12L))
  expect_all_true(is.na(cl$n_maxt_sig[cl$method == "mcz"]))

  fit <- smry$fit
  expect_setequal(
    fit$statistic[fit$model == "main/m1" & fit$hemi == "lh"],
    c("AIC", "Conditional R\u00b2", "Marginal R\u00b2", "ICC id")
  )
  expect_identical(
    fit$median[fit$model == "fast" & fit$statistic == "aic"],
    99
  )
})

test_that("summarize_results filters models, measures and hemispheres", {
  root <- local_fake_project()
  smry <- summarize_results(
    root,
    model = c("m2", "m1"),
    hemi = "rh",
    verbose = FALSE
  )
  expect_identical(smry$models$model, c("m2", "m1"))
  expect_identical(unique(smry$models$hemi), "rh")

  expect_snapshot(
    error = TRUE,
    summarize_results(root, measure = "volume")
  )
})

test_that("coverage is the cluster size over the vertices of the template", {
  expect_equal(
    coverage_percent(
      list(list(cluster_size = 30), list(cluster_size = 34)),
      640
    ),
    10
  )
  expect_identical(coverage_percent(NULL, 640), 0)
})
