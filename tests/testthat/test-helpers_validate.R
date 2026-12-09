test_that("check_lambda_search accepts an object, a partial list, or NULL", {
  default <- lambda_search_control()

  expect_identical(check_lambda_search(NULL), default)
  expect_identical(check_lambda_search(default), default)

  # A partial list is completed with the defaults, not left incomplete
  got <- check_lambda_search(list(n_refine_rounds = 0L))
  expect_s3_class(got, "lambda_search_control")
  expect_identical(got$n_refine_rounds, 0L)
  expect_identical(got$n_refine, default$n_refine)
  expect_identical(got$grid, default$grid)
})

test_that("check_lambda_search rejects typos rather than ignoring them", {
  # Silently dropping an unknown name would leave the default in place while
  # the run looked like it had honoured the request
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_lambda_search(list(n_refine_round = 0L))
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_lambda_search(list(0L))
  )
  # See the note in test-tfce_helpers.R: match text that cannot be split by
  # `cli`'s line wrapping
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_lambda_search(c(0, 1, 2))
  )
})

test_that("check_formula only allows the brain as exposure when asked", {
  # Pipelines other than run_vw_lm keep rejecting it
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_formula(bmi ~ vw_thickness + age)
  )

  expect_equal(
    check_formula(bmi ~ vw_thickness + age, allow_exposure = TRUE),
    "thickness"
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_formula(bmi ~ vw_banana + age, allow_exposure = TRUE)
  )

  # ... and the brain variable is not required in the phenotype data
  d <- make_bx_data()$pheno
  d$folder_id <- paste0("sub-", seq_len(nrow(d)))
  expect_no_error(check_pheno_data(d, "folder_id", bmi ~ vw_thickness + age))
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_pheno_data(d, "folder_id", iq ~ vw_thickness + age)
  )
})

# Plotting tests require a stable local Python/nilearn/FreeSurfer setup
# ── Fixtures ──────────────────────────────────────────────────────────────────
# ── check_hemi & check_mask ───────────────────────────────────────────────────

test_that("check_hemi resolves file paths correctly", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- file.path(subj_dir, "results")
  lh_coef_file <- list.files(
    res_dir,
    pattern = "^lh\\..*\\.coef\\.mgh$",
    full.names = TRUE
  )[1]

  skip_if_not(file.exists(lh_coef_file), "Missing lh coef fixture")

  res <- check_hemi(lh_coef_file, "fsaverage")
  expect_type(res, "double")
  expect_gt(length(res), 0)
})

test_that("check_hemi errors on nonexistent files", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  expect_snapshot(
    check_hemi("nonexistent_file.mgh", "fsaverage"),
    error = TRUE
  )
})

test_that("check_hemi errors if vector length < declared fsaverage", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  short_vec <- rep(1, 100)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    res <- check_hemi(short_vec, "fsaverage")
  )
})

test_that("check_hemi warns on mismatched vector lengths", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  long_vec <- rep(1, 10000)
  expect_snapshot(
    res <- check_hemi(long_vec, "fsaverage3")
  )
  expect_equal(res, long_vec)
})

test_that("check_mask validates logical inputs", {
  skip_on_ci()
  skip_if_not_installed("reticulate")
  skip_if_no_freesurfer()

  valid_mask <- rep(TRUE, 163842)
  expect_equal(check_mask(valid_mask, "fsaverage"), valid_mask)

  expect_snapshot(
    check_mask(c(1, 2, 3), "fsaverage"),
    error = TRUE
  )
})

# ==============================================================================
# check_tfce_control
# ==============================================================================

test_that("check_tfce_control rejects missing or malformed settings", {
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_tfce_control(
      NULL,
      fs_template = "fsaverage3",
      hemi = "lh",
      verbose = FALSE
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_tfce_control(
      list(terms = "age"),
      fs_template = "fsaverage3",
      hemi = "lh",
      verbose = FALSE
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_tfce_control(
      tfce_control(),
      fs_template = "fsaverage3",
      hemi = "lh",
      verbose = FALSE
    )
  )
})

test_that("check_tfce_control passes a valid object through", {
  skip_if_not_installed("igraph")

  ctl <- tfce_control(terms = "age", nperm = 10, p = 0.5)

  expect_equal(
    check_tfce_control(
      ctl,
      fs_template = "fsaverage3",
      hemi = "lh",
      verbose = FALSE
    ),
    ctl
  )
})

test_that("check_formula works with valid and invalid input", {
  good_formula <- as.formula("vw_thickness ~ age + sex")

  bad_formula <- "not_a_formula"
  bad_metric <- as.formula("charliexcx ~ age + sex")

  # check_formula accepts valid formula and returns measure
  expect_equal(check_formula(good_formula), "thickness")
  # check_formula rejects invalid formula
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_formula(bad_formula)
  )
  # check_formula rejects unknown measures
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_formula(bad_metric)
  )
})

test_that("check_measure handles valid metrics", {
  # should not error for each allowed metric
  valid_metrics <- c(
    "thickness",
    "area",
    "area.pial",
    "curv",
    "jacobian_white",
    "pial",
    "pial_lgi",
    "sulc",
    "volume",
    "w_g.pct",
    "white.H",
    "white.K"
  )

  for (m in valid_metrics) {
    expect_invisible(check_measure(m))
    expect_no_error(check_measure(m))
  }
})

test_that("check_measure rejects invalid metrics", {
  invalid_metric <- "charliexcx"

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_measure(invalid_metric)
  )
})

test_that("check_data_list validates structure and contents", {
  withr::local_seed(42)
  good_formula <- as.formula("vw_thickness ~ age + sex")

  df <- data.frame(folder_id = 1:3, age = 20:22, sex = c("M", "F", "M"))
  data_list <- list(df)

  # check_data_list accepts valid data_list
  expect_null(check_data_list(data_list, "folder_id", good_formula))

  # check_data_list errors when data_list is malformed
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(list(), "folder_id", good_formula)
  )

  bad_data_list <- list(df, df[, -2])
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(bad_data_list, "folder_id", good_formula)
  )

  shuffled_data_list <- list(df, df[sample(1:nrow(df), nrow(df)), ])
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(shuffled_data_list, "folder_id", good_formula)
  )

  # check_data_list errors on missing folder_id
  df_wrongID <- df
  names(df_wrongID)[1] <- 'id'
  bad_data_list <- list(df_wrongID)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(bad_data_list, "folder_id", good_formula)
  )

  # check_data_list errors when there are NAs in folder_id
  df_nainID <- df
  df_nainID$folder_id[1] <- NA
  bad_data_list <- list(df_nainID)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(bad_data_list, "folder_id", good_formula)
  )

  # check_data_list errors on duplicate folder_id
  df_dupID <- df
  df_dupID$folder_id[2] <- df_dupID$folder_id[1]
  bad_data_list <- list(df_dupID)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(bad_data_list, "folder_id", good_formula)
  )

  # check_data_list errors on missing formula variable
  df_nosex <- df[, c('folder_id', 'age')]
  bad_data_list <- list(df_nosex)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_data_list(bad_data_list, "folder_id", good_formula)
  )
})

test_that("check_weights validates weight input correctly", {
  df <- data.frame(folder_id = 1:4, age = 20:23, weight_var = c(1, 1.5, 2, 1))

  good_weight_vector <- c(1, 2, 1, 2)
  short_weight_vector <- c(1, 2)
  bad_weight_format1 <- c('1', '2', '1', '2')
  bad_weight_format2 <- list(1, 2, 1, 2)

  # check_weights works when weights are not provided
  expect_silent(check_weights(NULL, df))
  # check_weights works with either a variable in data or a numeric vector
  expect_silent(check_weights("weight_var", df))
  expect_silent(check_weights(good_weight_vector, df))

  # check_weights errors if weight variable is not in data
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_weights("missing_weight", df)
  )
  # check_weights errors if weight vector does not have the correct dimensions
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_weights(short_weight_vector, df)
  )
  # check_weights errors if weight vector is not numeric
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_weights(bad_weight_format1, df)
  )
  # check_weights errors if weight vector is not a vector
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_weights(bad_weight_format2, df)
  )
})

test_that("check_cores adjusts the number of cores and warns", {
  skip_on_cran() # system-specific

  # check_cores returns valid core number
  expect_gte(check_cores(1), 1)
  expect_type(check_cores(1), "integer")
  # handles non-numeric inputs as well
  expect_type(check_cores(1.1), "integer")
  expect_type(check_cores("1"), "integer")

  # check_cores warns and reduces the number of cores if too high
  expect_type(check_cores(100), "integer")
  # check_cores errors on invalid core number
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_cores(0))
})

test_that("check_numeric_param: non-numeric errors", {
  x <- "a"
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_numeric_param(x)
  )
})

test_that("check_numeric_param: non-scalar errors", {
  x <- c(1, 2)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_numeric_param(x)
  )
})

test_that("check_numeric_param: integer constraint errors", {
  x <- 2.5
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_numeric_param(x, integer = TRUE)
  )
})

test_that("check_numeric_param: range constraint errors", {
  x <- 0
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_numeric_param(x, lower = 1, upper = 10)
  )

  y <- 11
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_numeric_param(y, lower = 1, upper = 10)
  )
})

test_that("check_numeric_param: set membership errors", {
  x <- 4.5
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_numeric_param(x, set = c(2, 3, 4))
  )
})

test_that("check_numeric_param: passes for valid inputs", {
  # No error expected, so no snapshot needed
  y <- 3
  expect_invisible(check_numeric_param(
    y,
    lower = 1,
    upper = 10,
    integer = TRUE,
    set = c(2, 3, 4)
  ))
})

# ==============================================================================
# check_mtc
# ==============================================================================

test_that("check_mtc accepts a single strategy", {
  expect_equal(check_mtc("mcz"), "mcz")
  expect_equal(check_mtc("fdr"), "fdr")
  expect_equal(check_mtc("rft"), "rft")
})

test_that("check_mtc accepts several strategies and canonicalises them", {
  expect_equal(check_mtc(c("fdr", "rft")), c("rft", "fdr"))
  # order follows MTC_METHODS, not the order the user typed
  expect_equal(check_mtc(c("rft", "fdr", "mcz")), c("mcz", "rft", "fdr"))
  # duplicates are dropped
  expect_equal(check_mtc(c("fdr", "fdr", "mcz")), c("mcz", "fdr"))
})

test_that("check_mtc rejects unknown strategies", {
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc("nonsense")
  )
  # named even when mixed with valid ones
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc(c("fdr", "bogus"))
  )
})

test_that("check_mtc rejects non-character and empty input", {
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_mtc(42))
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc(character(0))
  )
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_mtc(NULL))
})

test_that("check_mtc gates tfce on the pipeline", {
  # Not available in the lme4-based pipelines...
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc("tfce", call_fn = "run_vw_lmm")
  )
  # ... and the message points at the pipeline that does support it
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_mtc("tfce"))
  # ... but fine where a permutation null is affordable
  expect_equal(check_mtc("tfce", call_fn = "run_vw_lm"), "tfce")
  expect_equal(
    check_mtc(c("tfce", "fdr"), call_fn = "run_vw_fastlmm"),
    c("fdr", "tfce")
  )
})

test_that("check_mtc gives the registered reason for refusing tfce", {
  # "cost": the model is fitted one vertex at a time. The message should offer
  # a faster pipeline, because that is the thing that would actually help.
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc("tfce", call_fn = "run_vw_lmm")
  )

  # "nodata": nothing to permute at any price. Saying "unaffordable" here would
  # send the user looking for a faster model, which cannot help. These two
  # pipelines must NOT get the cost message.
  for (fn in c("run_vw_meta", "run_vw_fed_aggr")) {
    expect_snapshot(
      error = TRUE,
      transform = scrub_snapshot,
      check_mtc("tfce", call_fn = fn)
    )
    # and must not claim it is a matter of cost
    msg <- tryCatch(check_mtc("tfce", call_fn = fn), error = conditionMessage)
    expect_no_match(msg, "affordable")
  }

  # Every pipeline that calls `check_mtc()` has to be registered, or the
  # reason would be a guess
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    check_mtc("fdr", call_fn = "run_vw_notapipeline")
  )
})


test_that("check_random_effects requires a random-effect term", {
  expect_invisible(check_random_effects(vw_area ~ age + (1 | id)))
  expect_snapshot(error = TRUE, check_random_effects(vw_area ~ age))
})

test_that("check_se_type() validates the robust standard error settings", {
  d <- data.frame(id = 1:3, x = 1:3)
  expect_no_error(check_se_type("model", NULL, d, mtc = "mcz"))
  expect_no_error(check_se_type("robust", "id", d, mtc = c("mcz", "fdr")))
  expect_snapshot(error = TRUE, check_se_type("model", "id", d, mtc = "mcz"))
  expect_snapshot(error = TRUE, check_se_type("robust", "nope", d, mtc = "mcz"))
  expect_snapshot(error = TRUE, check_se_type("robust", NULL, d, mtc = "tfce"))
})
