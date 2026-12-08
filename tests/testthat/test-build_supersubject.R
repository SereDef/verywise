# ==============================================================================
# build_supersubject
# ==============================================================================

test_that("build_supersubject returns FBM with correct dimensions for valid input", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- withr::local_tempdir()
  measure <- "area"
  hemi <- "lh"
  n_cores <- 1
  fwhmc <- "fwhm10"
  fs_template <- "fsaverage3"
  tolerate_surf_not_found <- 2

  ss <- build_supersubject(
    subj_dir = subj_dir,
    folder_ids = folder_ids,
    supsubj_dir = supsubj_dir,
    measure = measure,
    hemi = hemi,
    n_cores = n_cores,
    fwhmc = fwhmc,
    fs_template = fs_template,
    tolerate_surf_not_found = tolerate_surf_not_found,
    save_rds = FALSE,
    verbose = FALSE
  )

  expect_s4_class(ss, "FBM")
  expect_equal(dim(ss), c(length(folder_ids), 642))
})

test_that("build_supersubject errors if missing folders exceed tolerate_surf_not_found", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- withr::local_tempdir()
  measure <- "area"
  hemi <- "lh"
  n_cores <- 1
  fs_template <- "fsaverage3"
  tolerate_surf_not_found <- 2

  too_many_missing_folders <- folder_ids
  too_many_missing_folders[1:3] <- c(
    "site1/missing_sub1",
    "site1/missing_sub2",
    "site1/missing_sub3"
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    build_supersubject(
      subj_dir = subj_dir,
      folder_ids = too_many_missing_folders,
      supsubj_dir = supsubj_dir,
      measure = measure,
      hemi = hemi,
      fs_template = fs_template,
      n_cores = n_cores,
      tolerate_surf_not_found = tolerate_surf_not_found,
      save_rds = FALSE,
      verbose = FALSE
    )
  )
})

test_that("build_supersubject warns and continues if missing folders under cutoff", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- withr::local_tempdir()
  measure <- "area"
  hemi <- "lh"
  n_cores <- 1
  fs_template <- "fsaverage3"
  tolerate_surf_not_found <- 2

  some_missing_folders <- folder_ids
  some_missing_folders[1] <- "site1/missing_sub1"

  expect_warning(
    build_supersubject(
      subj_dir = subj_dir,
      folder_ids = some_missing_folders,
      supsubj_dir = supsubj_dir,
      measure = measure,
      hemi = hemi,
      fs_template = fs_template,
      n_cores = n_cores,
      tolerate_surf_not_found = tolerate_surf_not_found,
      save_rds = FALSE,
      verbose = FALSE
    ),
    regexp = "not found in `subj_dir`"
  )
})

test_that("build_supersubject keeps every issue of a build in its log, and resets it on rebuild", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  measure <- "area"
  hemi <- "lh"
  n_cores <- 1
  fs_template <- "fsaverage3"
  tolerate_surf_not_found <- 2

  out_dir <- withr::local_tempdir()
  log_file <- file.path(out_dir, "lh.area.issues.log")

  # A missing folder, plus a folder without the surface file
  ids <- folder_ids
  ids[1] <- "site1/missing_sub1"
  subj_copy <- withr::local_tempdir()
  file.copy(
    list.files(subj_dir, full.names = TRUE),
    subj_copy,
    recursive = TRUE
  )
  dir.create(
    file.path(subj_copy, "site9", "sub-9_ses-01", "surf"),
    recursive = TRUE
  )
  ids <- c(ids, "site9/sub-9_ses-01")

  build <- function(ids) {
    suppressWarnings(build_supersubject(
      subj_dir = subj_copy,
      folder_ids = ids,
      supsubj_dir = out_dir,
      measure = measure,
      hemi = hemi,
      fs_template = fs_template,
      n_cores = n_cores,
      tolerate_surf_not_found = tolerate_surf_not_found,
      save_rds = FALSE,
      verbose = FALSE
    ))
  }

  build(ids)
  log <- readLines(log_file)
  expect_match(log, "missing_sub1", all = FALSE)
  expect_match(log, "sub-9_ses-01", all = FALSE)

  # A clean rebuild starts a fresh log
  build(folder_ids)
  expect_no_file(log_file)
})

test_that("build_supersubject works with parallel processing", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- withr::local_tempdir()
  measure <- "area"
  hemi <- "lh"
  fwhmc <- "fwhm10"
  fs_template <- "fsaverage3"
  tolerate_surf_not_found <- 2

  more_cores <- min(2, parallel::detectCores(logical = FALSE))
  if (more_cores < 2) {
    skip("Not enough cores for parallel test")
  }

  withr::local_envvar(c(
    OPENBLAS_NUM_THREADS = 1,
    OMP_NUM_THREADS = 1,
    MKL_NUM_THREADS = 1,
    VECLIB_MAXIMUM_THREADS = 1,
    NUMEXPR_NUM_THREADS = 1
  ))

  ss <- build_supersubject(
    subj_dir = subj_dir,
    folder_ids = folder_ids,
    supsubj_dir = supsubj_dir,
    measure = measure,
    hemi = hemi,
    n_cores = more_cores,
    fwhmc = fwhmc,
    fs_template = fs_template,
    tolerate_surf_not_found = tolerate_surf_not_found,
    save_rds = FALSE,
    verbose = FALSE
  )
  expect_s4_class(ss, "FBM")
  expect_equal(dim(ss), c(length(folder_ids), 642))
})

test_that("build_supersubject creates output files when save_rds = TRUE", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- withr::local_tempdir()
  measure <- "area"
  hemi <- "lh"
  n_cores <- 1
  fwhmc <- "fwhm10"
  fs_template <- "fsaverage3"
  tolerate_surf_not_found <- 2

  ss <- build_supersubject(
    subj_dir = subj_dir,
    folder_ids = folder_ids,
    supsubj_dir = supsubj_dir,
    measure = measure,
    hemi = hemi,
    n_cores = n_cores,
    fwhmc = fwhmc,
    fs_template = fs_template,
    tolerate_surf_not_found = tolerate_surf_not_found,
    save_rds = TRUE,
    verbose = FALSE
  )

  # Check that the .bk and .rds files exist
  bk_file <- file.path(
    supsubj_dir,
    paste(hemi, measure, fs_template, "supersubject.bk", sep = ".")
  )
  rds_file <- file.path(
    supsubj_dir,
    paste(hemi, measure, fs_template, "supersubject.rds", sep = ".")
  )
  row_file <- file.path(
    supsubj_dir,
    paste(hemi, measure, "ss.rownames.csv", sep = ".")
  )
  expect_file_exists(bk_file)
  expect_file_exists(rds_file)
  expect_file_exists(row_file)
})

# ==============================================================================
# subset_supersubject
# ==============================================================================

test_that("subset_supersubject works with matching IDs", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- local_fs3_supersubject()
  measure <- "area"
  hemi <- "lh"
  fs_template <- "fsaverage3"
  supsubj_file <- paste(
    hemi,
    measure,
    fs_template,
    "supersubject.rds",
    sep = '.'
  )

  new_supsubj_dir <- file.path(withr::local_tempdir(), 'subset')
  id_subset_idx <- c(1, 3, 5, 10)
  id_subset <- folder_ids[id_subset_idx]

  new_ss <- subset_supersubject(
    supsubj_dir = supsubj_dir,
    supsubj_file = supsubj_file,
    folder_ids = id_subset,
    new_supsubj_dir = new_supsubj_dir,
    fs_template = fs_template
  )

  og_ss <- bigstatsr::big_attach(file.path(supsubj_dir, supsubj_file))

  expect_s4_class(new_ss, "FBM")
  expect_equal(og_ss[id_subset_idx, ], new_ss[])

  new_names <- scan(
    file.path(new_supsubj_dir, "lh.area.ss.rownames.csv"),
    what = character(),
    sep = "\n",
    quiet = TRUE
  )

  expect_equal(new_names, id_subset)

  expect_file_exists(file.path(
    new_supsubj_dir,
    gsub('.rds$', '.bk', supsubj_file)
  ))
})

test_that("subset_supersubject returns original matrix when no subsetting is required", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- local_fs3_supersubject()
  measure <- "area"
  hemi <- "lh"
  fs_template <- "fsaverage3"
  supsubj_file <- paste(
    hemi,
    measure,
    fs_template,
    "supersubject.rds",
    sep = '.'
  )

  new_supsubj_dir <- file.path(withr::local_tempdir(), 'no_subset')

  no_change_ss <- subset_supersubject(
    supsubj_dir = supsubj_dir,
    supsubj_file = supsubj_file,
    folder_ids = folder_ids,
    new_supsubj_dir = new_supsubj_dir,
    fs_template = fs_template
  )

  og_ss <- bigstatsr::big_attach(file.path(supsubj_dir, supsubj_file))

  expect_s4_class(no_change_ss, "FBM")
  expect_equal(og_ss[], no_change_ss[])

  # No ss.rownames or new backing file is created
  expect_no_file(file.path(
    new_supsubj_dir,
    gsub('.rds$', '.bk', supsubj_file)
  ))
})

test_that("subset_supersubject warns when some IDs missing", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- local_fs3_supersubject()
  measure <- "area"
  hemi <- "lh"
  fs_template <- "fsaverage3"
  supsubj_file <- paste(
    hemi,
    measure,
    fs_template,
    "supersubject.rds",
    sep = '.'
  )

  new_supsubj_dir <- withr::local_tempdir()

  expect_warning(
    subset_supersubject(
      supsubj_dir = supsubj_dir,
      supsubj_file = supsubj_file,
      folder_ids = c(folder_ids[1:6], 'not_a_person'), # One missing
      new_supsubj_dir = new_supsubj_dir,
      fs_template = fs_template
    ),
    regexp = "observations specified in phenotype were not found"
  )
})

test_that("subset_supersubject errors when too many IDs are missing", {
  subj_dir <- test_path("fixtures", "fs3")
  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))
  folder_ids <- pheno$folder_id
  supsubj_dir <- local_fs3_supersubject()
  measure <- "area"
  hemi <- "lh"
  fs_template <- "fsaverage3"
  supsubj_file <- paste(
    hemi,
    measure,
    fs_template,
    "supersubject.rds",
    sep = '.'
  )

  new_supsubj_dir <- withr::local_tempdir()

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    subset_supersubject(
      supsubj_dir = supsubj_dir,
      supsubj_file = supsubj_file,
      folder_ids = c(folder_ids[1:6], 1:25), # too many missings
      new_supsubj_dir = new_supsubj_dir,
      fs_template = fs_template
    )
  )
})

test_that("subset_supersubject subsets columns to lower-resolution templates", {
  subj_dir <- test_path("fixtures", "fs3")
  measure <- "area"
  hemi <- "lh"
  subj_dir_fa <- file.path(subj_dir, "..", "fs7")
  supsubj_dir_fa <- file.path(subj_dir_fa, "ss")
  supsubj_file_fa <- paste(
    hemi,
    measure,
    "fsaverage",
    "supersubject.rds",
    sep = "."
  )
  folder_ids_fa <- read.csv(file.path(subj_dir_fa, "phenotype.csv"))$folder_id

  new_supsubj_dir <- file.path(withr::local_tempdir(), "ss_col_only")

  new_ss <- subset_supersubject(
    supsubj_dir = supsubj_dir_fa,
    supsubj_file = supsubj_file_fa,
    folder_ids = folder_ids_fa, # all rows — column-only subsetting
    new_supsubj_dir = new_supsubj_dir,
    fs_template = "fsaverage3",
    verbose = FALSE
  )

  expect_s4_class(new_ss, "FBM")
  expect_equal(new_ss$nrow, length(folder_ids_fa))
  expect_equal(new_ss$ncol, 642L) # fsaverage3 vertex count
})

test_that("subset_supersubject subsets both rows and columns simultaneously", {
  subj_dir <- test_path("fixtures", "fs3")
  measure <- "area"
  hemi <- "lh"
  subj_dir_fa <- file.path(subj_dir, "..", "fs7")
  supsubj_dir_fa <- file.path(subj_dir_fa, "ss")
  supsubj_file_fa <- paste(
    hemi,
    measure,
    "fsaverage",
    "supersubject.rds",
    sep = "."
  )
  folder_ids_fa <- read.csv(file.path(subj_dir_fa, "phenotype.csv"))$folder_id

  new_supsubj_dir <- file.path(withr::local_tempdir(), "ss_row_and_col")
  id_subset <- folder_ids_fa[c(1L, 2L, 4L)]

  new_ss <- subset_supersubject(
    supsubj_dir = supsubj_dir_fa,
    supsubj_file = supsubj_file_fa,
    folder_ids = id_subset,
    new_supsubj_dir = new_supsubj_dir,
    fs_template = "fsaverage3",
    verbose = FALSE
  )

  og_ss <- bigstatsr::big_attach(file.path(supsubj_dir_fa, supsubj_file_fa))
  row_idx <- which(folder_ids_fa %in% id_subset)

  expect_equal(dim(new_ss), c(length(id_subset), 642L))
  expect_equal(new_ss[], og_ss[row_idx, seq_len(642L)])
})
