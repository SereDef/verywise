test_that("imp2list works correctly on mids files", {
  skip_if_not_installed("mice")
  data_dir <- test_path("fixtures", "fs3")

  pheno_file <- file.path(data_dir, "phenotype_mids.rds")

  mids_data <- read_pheno_file(pheno_file)

  data_list <- imp2list(mids_data)

  expect_type(data_list, "list") # Check if it's a data frame
  expect_length(data_list, 3) # object contains 3 imputed datasets
  expect_s3_class(data_list[[1]], "data.frame") # each element is a data.frame
})

test_that("imp2list() validates column names of a list of datasets", {
  a <- data.frame(x = 1, y = 2)
  expect_length(imp2list(list(a, a)), 2)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    imp2list(list(a, data.frame(z = 1)))
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    imp2list(list(a, matrix(1:2, 1)))
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    imp2list(list(matrix(1:2, 1), matrix(1:2, 1)))
  )
})
