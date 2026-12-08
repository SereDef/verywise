# Test read_pheno_file function
test_that("read_pheno_file works for supported extensions", {
  data_dir <- test_path("fixtures", "fs3")

  # Mocking file existence and loading functionality
  pheno_file1 <- file.path(data_dir, "phenotype.csv")
  pheno_file2 <- file.path(data_dir, "phenotype_mids.rds")

  data1 <- read_pheno_file(pheno_file1)
  data2 <- read_pheno_file(pheno_file2)

  expect_s3_class(data1, "data.frame") # Check if it's a data frame
  expect_s3_class(data2, "mids") # Check if it's a mids object
})

test_that("read_pheno_file throws error for unsupported extensions", {
  data_dir <- test_path("fixtures", "fs3")

  pheno_file <- file.path(
    data_dir,
    "site1/sub-1_ses-01",
    "surf/lh.area.fwhm10.fsaverage3.mgh"
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    read_pheno_file(pheno_file)
  )
})

test_that("read_pheno_file throws error if file is not found", {
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    read_pheno_file("non_existent_file.txt")
  )
})


test_that("load_pheno can refuse imputed data", {
  data_list <- list(make_long(), make_long())
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    load_pheno(
      data_list,
      formula = vw_area ~ age,
      folder_id = NULL,
      allow_imputed = FALSE,
      verbose = FALSE
    )
  )
})
