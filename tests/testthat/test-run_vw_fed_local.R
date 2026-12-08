# ── 1. Input validation ────────────────────────────────────────────────────────

test_that('missing formula or unknown outcome throws an error', {
  subj_dir <- test_path('fixtures', 'fed')
  outp_dir <- withr::local_tempdir()

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_fed_local(
      site_name = 'site1',
      formula = 'some ~ silly + formula',
      pheno = file.path(subj_dir, 'site1', 'phenotype.csv'),
      subj_dir = file.path(subj_dir, 'site1'),
      outp_dir = outp_dir
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_fed_local(
      site_name = 'site1',
      formula = vw_pokemon ~ sex + age,
      pheno = file.path(subj_dir, 'site1', 'phenotype.csv'),
      subj_dir = file.path(subj_dir, 'site1'),
      outp_dir = outp_dir
    )
  )
})

test_that('missing subj_dir throws an error', {
  subj_dir <- test_path('fixtures', 'fed')
  test_formula <- vw_area ~ sex + age
  outp_dir <- withr::local_tempdir()

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_fed_local(
      site_name = 'site1',
      formula = test_formula,
      pheno = file.path(subj_dir, 'site1', 'phenotype.csv'),
      subj_dir = file.path(subj_dir, 'nonexistent_dir'),
      outp_dir = outp_dir
    )
  )
})

test_that('pheno missing folder_id column throws an error', {
  subj_dir <- test_path('fixtures', 'fed')
  test_formula <- vw_area ~ sex + age
  outp_dir <- withr::local_tempdir()

  pheno <- utils::read.csv(file.path(subj_dir, 'site1', 'phenotype.csv'))
  pheno$folder_id <- NULL

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    run_vw_fed_local(
      site_name = 'site1',
      formula = test_formula,
      pheno = pheno,
      subj_dir = file.path(subj_dir, 'site1'),
      outp_dir = outp_dir
    )
  )
})

# ── 2. Successful execution ───────────────────────────────────────────────────

test_that('run_vw_fed_local completes without error', {
  subj_dir <- test_path('fixtures', 'fed')
  test_formula <- vw_area ~ sex + age
  outp_dir <- withr::local_tempdir()

  site <- 'site1'

  local_test <- run_vw_fed_local(
    site_name = site,
    formula = test_formula,
    pheno = file.path(subj_dir, site, 'phenotype.csv'),
    subj_dir = file.path(subj_dir, site),
    outp_dir = outp_dir
  )

  expect_type(local_test, 'list')
  expect_named(
    local_test,
    c(
      'n_obs',
      'terms',
      'XtX',
      'X1',
      'fs_template',
      'n_good_vx',
      'date_created',
      'verywise_version',
      'XtY',
      'psumsY'
    ),
    ignore.order = TRUE
  )

  expect_type(local_test$n_obs, 'integer')
  expect_equal(local_test$n_obs, 30L)
  expect_equal(local_test$fs_template, 'fsaverage')
  expect_equal(local_test$terms, c('(Intercept)', 'sex', 'age'))
  expect_gt(local_test$n_good_vx, 0L)
  # expect_lte(local_test$n_good_vx, 10242L)  # fsaverage5 total vertices

  p <- length(local_test$terms)
  n_verts <- count_vertices('fsaverage')

  expect_length(local_test$X1, p)
  expect_true(is.matrix(local_test$XtX))
  expect_equal(dim(local_test$XtX), c(p, p))

  expect_s4_class(local_test$XtY, 'FBM')
  expect_equal(local_test$XtY$nrow, p)
  expect_equal(local_test$XtY$ncol, n_verts)

  expect_s4_class(local_test$psumsY, 'FBM')
  expect_equal(local_test$psumsY$nrow, 2L)
  expect_equal(local_test$psumsY$ncol, n_verts)

  bk_files <- list.files(outp_dir, pattern = '\\.bk$', recursive = TRUE)
  expect_gte(length(bk_files), 2L) # at least XtY and psumsY

  rds_files <- list.files(
    outp_dir,
    pattern = '\\.static\\.rds$',
    recursive = TRUE
  )
  expect_length(rds_files, 1L)
})

test_that("compress_local() only archives the payload of the requested site", {
  outp_dir <- withr::local_tempdir()

  outp_dir <- withr::local_tempdir()
  payload <- c("XtY.rds", "XtY.bk", "psumsY.rds", "psumsY.bk", "static.rds")
  for (site in c("site1", "site2")) {
    file.create(file.path(outp_dir, paste(site, "lh.area", payload, sep = ".")))
  }

  compress_local(outp_dir = outp_dir, site_name = "site1")

  archived <- utils::untar(file.path(outp_dir, "site1.tar.gz"), list = TRUE)
  expect_setequal(
    basename(archived),
    paste("site1.lh.area", payload, sep = ".")
  )
  # The other site's files are untouched
  expect_length(list.files(outp_dir, pattern = "^site2\\."), length(payload))
})
