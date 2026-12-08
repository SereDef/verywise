set.seed(42)
good_formula <- as.formula("vw_thickness ~ age + sex")

test_that("check_formula works with valid and invalid input", {

  bad_formula <- "not_a_formula"
  bad_metric <- as.formula("charliexcx ~ age + sex")

  # check_formula accepts valid formula and returns measure
  expect_equal(check_formula(good_formula), "thickness")
  # check_formula rejects invalid formula
  expect_error(check_formula(bad_formula),
               regexp = "`formula` must be a valid R formula object")
  # check_formula rejects unknown measures
  expect_error(check_formula(bad_metric),
               regexp = "should be a brain surface metric.")
})

test_that("check_measure handles valid metrics", {
  # should not error for each allowed metric
  valid_metrics <- c(
    "thickness", "area", "area.pial", "curv", "jacobian_white", "pial",
    "pial_lgi", "sulc", "volume", "w_g.pct", "white.H", "white.K"
  )
  
  for (m in valid_metrics) {
    expect_invisible(check_measure(m))
    expect_no_error(check_measure(m))
  }
})

test_that("check_measure rejects invalid metrics", {
  invalid_metric <- "charliexcx"
  
  expect_error(
    check_measure(invalid_metric),
    regexp = "is not a valid metric",
    fixed  = TRUE
  )
})

test_that("check_data_list validates structure and contents", {
  df <- data.frame(folder_id = 1:3,
                   age = 20:22,
                   sex = c("M", "F", "M"))
  data_list <- list(df)

  # check_data_list accepts valid data_list
  expect_null(check_data_list(data_list, "folder_id", good_formula))

  # check_data_list errors when data_list is malformed
  expect_error(check_data_list(list(), "folder_id", good_formula),
               regexp = "must be a non-empty list")

  bad_data_list <- list(df, df[, -2])
  expect_error(check_data_list(bad_data_list, "folder_id", good_formula),
               regexp = " must have identical dimensions")

  shuffled_data_list <- list(df, df[sample(1:nrow(df), nrow(df)), ])
  expect_error(check_data_list(shuffled_data_list, "folder_id", good_formula),
               regexp = " must have identical dimensions")

  # check_data_list errors on missing folder_id
  df_wrongID <- df; names(df_wrongID)[1] <- 'id'
  bad_data_list <- list(df_wrongID)
  expect_error(check_data_list(bad_data_list, "folder_id", good_formula),
               regexp = "not found in data")

  # check_data_list errors when there are NAs in folder_id
  df_nainID <- df; df_nainID$folder_id[1] <- NA
  bad_data_list <- list(df_nainID)
  expect_error(check_data_list(bad_data_list, "folder_id", good_formula),
               regexp = "contains missing values")

  # check_data_list errors on duplicate folder_id
  df_dupID <- df; df_dupID$folder_id[2] <- df_dupID$folder_id[1]
  bad_data_list <- list(df_dupID)
  expect_error(check_data_list(bad_data_list, "folder_id", good_formula),
               regexp = "contains duplicates")

  # check_data_list errors on missing formula variable
  df_nosex <- df[,c('folder_id', 'age')]
  bad_data_list <- list(df_nosex)
  expect_error(check_data_list(bad_data_list, "folder_id", good_formula),
               regexp = "not present in the data")
})

test_that("check_path creates or checks path correctly", {

  tmp <- file.path(withr::local_tempdir(), "nonexistent_subdir")

  # check_path errors if directory does not exist
  expect_error(check_path(tmp), regexp = "does not exist")

  tmp2 <- file.path(withr::local_tempdir(), "should_be_created")
  expect_false(dir.exists(tmp2))
  
  # check_path warns and creates the directory when create_if_not = TRUE
  expect_no_error(check_path(tmp2, create_if_not = TRUE))
  expect_true(dir.exists(tmp2))

  tmp3 <- withr::local_tempdir()
  result <- check_path(tmp3)
  expect_equal(result, tmp3)

  outp_dir <- NULL
  result_default <- check_path(outp_dir)
  expect_true(dir.exists(result_default))
  expect_match(result_default, "verywise_results$")
  unlink(result_default, recursive = TRUE)  # cleanup

})

test_that("check_stack_file writes or validates stack_names.txt", {
  fixed_terms <- c("age", "sex")

  tmp <- tempfile()
  dir.create(tmp)

  expect_silent(check_stack_file(fixed_terms, tmp))

  # Tamper file
  writeLines("corrupted", file.path(tmp, "stack_names.txt"))
  expect_error(check_stack_file(fixed_terms, tmp),
               regexp = "file already exists.*different than expected")
})

test_that("check_weights validates weight input correctly", {
  df <- data.frame(folder_id = 1:4,
                   age = 20:23,
                   weight_var = c(1, 1.5, 2, 1))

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
  expect_error(check_weights("missing_weight", df),
               regexp = "Weights variable 'missing_weight' not found")
  # check_weights errors if weight vector does not have the correct dimensions
  expect_error(check_weights(short_weight_vector, df),
               regexp = "not the same dimensions")
  # check_weights errors if weight vector is not numeric
  expect_error(check_weights(bad_weight_format1, df),
               regexp = "The weights format you provided is not valid")
  # check_weights errors if weight vector is not a vector
  expect_error(check_weights(bad_weight_format2, df),
               regexp = "The weights format you provided is not valid")
})

test_that("check_cores adjusts the number of cores and warns", {
  skip_on_cran()  # system-specific

  # check_cores returns valid core number
  expect_true(check_cores(1) >= 1)
  expect_type(check_cores(1), "integer")
  # handles non-numeric inputs as well
  expect_type(check_cores(1.1), "integer")
  expect_type(check_cores("1"), "integer")

  # check_cores warns and reduces the number of cores if too high
  expect_type(check_cores(100), "integer")
  # check_cores errors on invalid core number
  expect_error(check_cores(0),
               regexp = "should be an integer that is 1 or higher")
})

test_that("check_numeric_param: non-numeric errors", {
  x <- "a"
  expect_snapshot(error = TRUE, check_numeric_param(x))
})

test_that("check_numeric_param: non-scalar errors", {
  x <- c(1, 2)
  expect_snapshot(error = TRUE, check_numeric_param(x))
})

test_that("check_numeric_param: integer constraint errors", {
  x <- 2.5
  expect_snapshot(error = TRUE, check_numeric_param(x, integer = TRUE))
})

test_that("check_numeric_param: range constraint errors", {
  x <- 0
  expect_snapshot(error = TRUE, check_numeric_param(x, lower = 1, upper = 10))

  y <- 11
  expect_snapshot(error = TRUE, check_numeric_param(y, lower = 1, upper = 10))
})

test_that("check_numeric_param: set membership errors", {
  x <- 4.5
  expect_snapshot(error = TRUE, check_numeric_param(x, set = c(2, 3, 4)))
})

test_that("check_numeric_param: passes for valid inputs", {
  # No error expected, so no snapshot needed
  y <- 3
  expect_invisible(check_numeric_param(y, lower = 1, upper = 10,
                                       integer = TRUE, set = c(2, 3, 4)))
})

# Note: check_freesurfer_setup modifies environment variables and calls system
# commands, so it's best tested in an integration

# test_that("check_freesurfer_setup errors when FreeSurfer home is not set up", {
#
#   skip_if(Sys.getenv("FREESURFER_HOME") != "")
#
#   expect_error(check_freesurfer_setup(""),
#                regexp = 'FREESURFER_HOME needs to be specified or set up')
#   expect_error(check_freesurfer_setup(NULL),
#                regexp = 'FREESURFER_HOME needs to be specified or set up')
#
#   not_fs_home <- tmp()
#   expect_error(check_freesurfer_setup(not_fs_home),
#                regexp = 'not a FREESURFER_HOME directory')
# })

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
  expect_error(check_mtc("nonsense"), regexp = "Unknown multiple testing correction")
  # named even when mixed with valid ones
  expect_error(check_mtc(c("fdr", "bogus")), regexp = "bogus")
})

test_that("check_mtc rejects non-character and empty input", {
  expect_error(check_mtc(42), regexp = "must be a character vector")
  expect_error(check_mtc(character(0)), regexp = "must be a character vector")
  expect_error(check_mtc(NULL), regexp = "must be a character vector")
})

test_that("check_mtc gates tfce on the pipeline", {
  # Not available in the lme4-based pipelines...
  expect_error(check_mtc("tfce", call_fn = "run_vw_lmm"),
               regexp = "not available in")
  # ... and the message points at the pipeline that does support it
  expect_error(check_mtc("tfce"), regexp = "run_vw_lm")
  # ... but fine where a permutation null is affordable
  expect_equal(check_mtc("tfce", call_fn = "run_vw_lm"), "tfce")
  expect_equal(check_mtc(c("tfce", "fdr"), call_fn = "run_vw_fastlmm"),
               c("fdr", "tfce"))
})

test_that("check_mtc gives the registered reason for refusing tfce", {
  # "cost": the model is fitted one vertex at a time. The message should offer
  # a faster pipeline, because that is the thing that would actually help.
  expect_error(check_mtc("tfce", call_fn = "run_vw_lmm"),
               regexp = "affordable")
  expect_error(check_mtc("tfce", call_fn = "run_vw_lmm"),
               regexp = "run_vw_fastlmm")

  # "nodata": nothing to permute at any price. Saying "unaffordable" here would
  # send the user looking for a faster model, which cannot help. These two
  # pipelines must NOT get the cost message.
  for (fn in c("run_vw_meta", "run_vw_fed_aggr")) {
    expect_error(check_mtc("tfce", call_fn = fn), regexp = "nothing to permute")
    expect_error(check_mtc("tfce", call_fn = fn), regexp = "summary statistics")
    # and must not claim it is a matter of cost
    msg <- tryCatch(check_mtc("tfce", call_fn = fn), error = conditionMessage)
    expect_false(grepl("affordable", msg))
  }

  # Every pipeline that calls `check_mtc()` has to be registered, or the
  # reason would be a guess
  expect_error(check_mtc("fdr", call_fn = "run_vw_notapipeline"),
               regexp = "MTC_TFCE_SUPPORT")
})

# ==============================================================================
# vw_pval_transform
# ==============================================================================

test_that("vw_pval_transform maps strategies to the extra output maps", {
  # FDR needs its own adjusted map
  expect_equal(vw_pval_transform("fdr"), "fdr")
  # both cluster-wise methods read the -log10(p) map, and only need it once
  expect_equal(vw_pval_transform("mcz"), "-log10p")
  expect_equal(vw_pval_transform("rft"), "-log10p")
  expect_equal(vw_pval_transform(c("mcz", "rft")), "-log10p")
  # combinations
  expect_equal(vw_pval_transform(c("fdr", "rft")), c("-log10p", "fdr"))
  expect_equal(vw_pval_transform(c("fdr", "mcz", "rft")), c("-log10p", "fdr"))
  # tfce builds its own maps from the permutation null
  expect_equal(vw_pval_transform("tfce"), character(0))
})

test_that("check_freesurfer_setup() errors clearly without FREESURFER_HOME", {
  withr::local_envvar(FREESURFER_HOME = "")
  expect_snapshot(error = TRUE, check_freesurfer_setup(NULL, verbose = FALSE))
  expect_snapshot(error = TRUE, check_freesurfer_setup("", verbose = FALSE))
})

test_that("check_freesurfer_setup() rejects a directory that is not FreeSurfer", {
  not_fs <- withr::local_tempdir(pattern = "with space")
  expect_snapshot(error = TRUE, check_freesurfer_setup(not_fs, verbose = FALSE),
                  transform = \(x) gsub(not_fs, "<dir>", x, fixed = TRUE))
})

test_that("check_freesurfer_setup() accepts a FreeSurfer path containing spaces", {
  fs_home <- skip_if_no_freesurfer()
  linked <- file.path(withr::local_tempdir(pattern = "fs home"), "freesurfer")
  file.symlink(fs_home, linked)
  withr::local_envvar(FREESURFER_HOME = Sys.getenv("FREESURFER_HOME"),
                      PATH = Sys.getenv("PATH"))
  expect_no_error(check_freesurfer_setup(linked, verbose = FALSE))
  expect_equal(Sys.getenv("FREESURFER_HOME"), linked)
})
