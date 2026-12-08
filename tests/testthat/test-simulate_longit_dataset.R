# ===========================================================================
# build_minimal_pheno
# ===========================================================================
test_that("build_minimal_pheno returns correct dimensions", {
  ds_multi <- list(
    cohort1  = list(sessions = c("01", "02", "03"), n_subjects = 30),
    cohort2  = list(sessions = c("01", "02"),       n_subjects = 25)
  )

  out <- build_minimal_pheno(ds_multi)
  # 3 sessions × 30 subj + 2 sessions × 25 subj = 140
  expect_equal(nrow(out), 3 * 30 + 2 * 25)
  expect_named(out, c("id", "site", "time", "folder_id"))
})

test_that("build_minimal_pheno produces correct folder_id format", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  out <- build_minimal_pheno(ds_single)
  expect_all_true(grepl("^cohort1/sub-\\d+_ses-0[12]$", out$folder_id))
})

test_that("build_minimal_pheno errors on duplicated sessions", {
  bad <- list(X = list(sessions = c("01", "01"), n_subjects = 5))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, build_minimal_pheno(bad))
})

test_that("build_minimal_pheno errors on n_subjects <= 0", {
  bad <- list(X = list(sessions = "01", n_subjects = 0))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, build_minimal_pheno(bad))
})

test_that("build_minimal_pheno errors on missing spec keys", {
  expect_snapshot(error = TRUE, transform = scrub_snapshot, build_minimal_pheno(list(X = list(sessions = "01"))))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, build_minimal_pheno(list(X = list(n_subjects = 5))))
})

# ===========================================================================
# simulate_long_pheno_data
# ===========================================================================
test_that("simulate_long_pheno_data returns correct row count", {
  ds_multi <- list(
    cohort1  = list(sessions = c("01", "02", "03"), n_subjects = 30),
    cohort2  = list(sessions = c("01", "02"),       n_subjects = 25)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_multi, bl, ch, verbose = FALSE)
  expect_equal(nrow(pheno), 3 * 30 + 2 * 25)
})

test_that("simulate_long_pheno_data always contains mandatory columns", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_single, bl, ch, verbose = FALSE)
  expect_all_true(c("site", "id", "time", "folder_id") %in% names(pheno))
})

test_that("simulate_long_pheno_data produces baseline covariate columns", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_single, bl, ch, verbose = FALSE)
  expect_all_true(c("age", "sex", "wisdom") %in% names(pheno))
})

test_that("sex is a factor constant within subject across sessions", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_single, bl, ch, verbose = FALSE)
  expect_s3_class(pheno$sex, "factor")
  sex_per_subj <- tapply(as.character(pheno$sex), pheno$id, function(x) length(unique(x)))
  expect_all_true(as.vector(sex_per_subj == 1))
})

test_that("age increases on average across sessions", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_single, bl, ch, verbose = FALSE)
  mean_age <- tapply(pheno$age, pheno$time, mean)
  expect_gt(mean_age["02"], mean_age["01"])
})

test_that("simulate_long_pheno_data is reproducible with same seed", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  p1 <- simulate_long_pheno_data(ds_single, bl, ch, seed = 42, verbose = FALSE)
  p2 <- simulate_long_pheno_data(ds_single, bl, ch, seed = 42, verbose = FALSE)
  expect_equal(p1, p2)
})

test_that("different seeds produce different data", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  p1 <- simulate_long_pheno_data(ds_single, bl, ch, seed = 1, verbose = FALSE)
  p2 <- simulate_long_pheno_data(ds_single, bl, ch, seed = 2, verbose = FALSE)
  expect_false(identical(p1$age, p2$age))
})

test_that("single-session data has no follow-up rows", {
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  ds_one <- list(X = list(sessions = "01", n_subjects = 10))
  pheno <- simulate_long_pheno_data(ds_one, bl, ch, verbose = FALSE)
  expect_equal(nrow(pheno), 10)
  expect_equal(unique(pheno$time), "01")
})

test_that("folder_id contains site, subject id, and session", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_single, bl, ch, verbose = FALSE)
  expect_all_true(grepl("^cohort1/sub-\\d+_ses-0[12]$", pheno$folder_id))
})

test_that("folder_id values are unique per observation", {
  ds_multi <- list(
    cohort1  = list(sessions = c("01", "02", "03"), n_subjects = 30),
    cohort2  = list(sessions = c("01", "02"),       n_subjects = 25)
  )
  bl <- list(
    age    = c(mean = 10, sd = 1),
    sex    = c(levels = c("Male", "Female")),
    wisdom = c(mean = 0, sd = 1)
  )
  ch <- list(
    age    = c(mean = 4, sd = 0.5),
    wisdom = c(mean = 1, sd = 0.5)
  )

  pheno <- simulate_long_pheno_data(ds_multi, bl, ch, verbose = FALSE)
  expect_equal(nrow(pheno), length(unique(pheno$folder_id)))
})

# ===========================================================================
# check_sim_pheno
# ===========================================================================
test_that("check_sim_pheno builds minimal pheno when pheno=NULL and no assocs", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  out <- check_sim_pheno(NULL, ds_single, list())
  expect_s3_class(out, "data.frame")
  expect_in("folder_id", names(out))
})

test_that("check_sim_pheno errors when pheno=NULL but associations exist", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  assoc <- list(temporalpole = c(age = 0.3))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_sim_pheno(NULL, ds_single, assoc))
})

test_that("check_sim_pheno errors when required column is missing", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  pheno <- data.frame(folder_id = "a/sub-1_ses-01")   # no 'age' column
  assoc <- list(temporalpole = c(age = 0.3))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_sim_pheno(pheno, ds_single, assoc))
})

test_that("check_sim_pheno passes a valid pheno through unchanged", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  pheno <- data.frame(folder_id = "a/sub-1_ses-01", age = 10)
  assoc <- list(temporalpole = c(age = 0.3))
  out <- check_sim_pheno(pheno, ds_single, assoc)
  expect_identical(out, pheno)
})

test_that("check_sim_pheno dummy-codes binary categorical predictors", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  # Regression test: a categorical predictor used to be coerced with
  # as.numeric(as.character(.)), turning "Male"/"Female" into NA (with only a
  # coercion warning), which silently simulated an all-NaN ROI.
  pheno <- data.frame(
    folder_id = paste0("a/sub-", 1:4, "_ses-01"),
    sex = factor(c("Male", "Female", "Male", "Female"),
                 levels = c("Male", "Female")),
    stringsAsFactors = FALSE)

  out <- expect_silent(check_sim_pheno(pheno, ds_single, list(temporalpole = c(sex = 0.5))))

  expect_type(out$sex, "double")
  expect_equal(out$sex, c(0, 1, 0, 1))          # first level is the reference
  expect_identical(out$folder_id, pheno$folder_id)  # not a predictor: untouched
})

test_that("check_sim_pheno handles the other predictor types", {
  ds_single <- list(
    cohort1 = list(sessions = c("01", "02"), n_subjects = 20)
  )

  assoc <- list(temporalpole = c(x = 1))
  v <- function(x) check_sim_pheno(
    data.frame(folder_id = paste0("a/sub-", seq_along(x), "_ses-01"), x = x),
    ds_single, assoc)$x

  expect_equal(v(c(1.5, 2.5)), c(1.5, 2.5))                 # numeric
  expect_equal(v(c(TRUE, FALSE)), c(1, 0))                   # logical
  expect_equal(v(c("a", "b")), c(0, 1))                      # character, binary
  expect_equal(v(factor(c("2", "7"))), c(2, 7))              # numeric labels

  # more than two categories: a single coefficient is ambiguous
  expect_snapshot(error = TRUE, transform = scrub_snapshot, v(factor(c("a", "b", "c"))))
})

test_that("simulate_freesurfer_data simulates a real binary-predictor effect", {
  skip_on_cran()

  path <- withr::local_tempdir()

  # The package default includes temporalpole = c(age = 1.3, sex = 0.5).
  # `sex` used to raise "NAs introduced by coercion" here.
  expect_no_warning(
    simulate_longit_dataset(
      path = path,
      data_structure = list(c1 = list(sessions = "01", n_subjects = 50)),
      hemi = "lh", measure = "thickness", fs_template = "fsaverage5",
      vw_sd = 0.2, subj_sd = 0.01, site_sd = 0,
      seed = 1, verbose = FALSE)
  )

  pheno <- utils::read.csv(file.path(path, "phenotype.csv"))
  roi <- locate_roi("temporalpole", n_verts = 10242, hemi = "lh", verbose = FALSE)

  Y <- vapply(pheno$folder_id, function(f) {
    load_mgh(file.path(path, f, "surf", "lh.thickness.fwhm10.fsaverage5.mgh"))[roi]
  }, numeric(sum(roi)))

  # The ROI must contain usable data, not NaN
  expect_all_true(as.vector(is.finite(Y)))

  # ... and the simulated effects must be recoverable
  pheno$sex <- factor(pheno$sex, levels = c("Male", "Female"))
  fit <- stats::lm(colMeans(Y) ~ age + sex, data = pheno)
  expect_equal(unname(coef(fit)["age"]), 1.3, tolerance = 0.1)
  expect_equal(unname(coef(fit)["sexFemale"]), 0.5, tolerance = 0.1)
})

# ===========================================================================
# check_roi_associations
# ===========================================================================
test_that("check_roi_associations allows empty list when simulate_other_rois=TRUE", {
  expect_equal(check_roi_associations(list(), simulate_other_rois = TRUE), list())
})

test_that("check_roi_associations errors on empty list when simulate_other_rois=FALSE", {
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_roi_associations(list(), simulate_other_rois = FALSE))
})

test_that("check_roi_associations errors on duplicated ROI names", {
  assoc <- list(temporalpole = c(age = 0.3), temporalpole = c(age = 0.5))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_roi_associations(assoc, simulate_other_rois = FALSE))
})

test_that("check_roi_associations errors on non-numeric association vector", {
  assoc <- list(temporalpole = c(age = "high"))
  expect_snapshot(error = TRUE, transform = scrub_snapshot, check_roi_associations(assoc, simulate_other_rois = FALSE))
})

# ===========================================================================
# simulate_freesurfer_data
# ===========================================================================

# Helper pheno shared across FS tests
test_that("simulate_freesurfer_data writes one .mgh file per observation", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  simulate_freesurfer_data(
    path             = tmp,
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  mgh_files <- list.files(tmp, pattern = "\\.mgh$", recursive = TRUE)
  expect_equal(length(mgh_files), nrow(pheno_fs))
})

test_that("simulate_freesurfer_data writes files in the correct path layout", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  simulate_freesurfer_data(
    path             = tmp,
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  # Every folder_id should have a surf/ subdirectory with an .mgh file
  expected_dirs <- file.path(tmp, pheno_fs$folder_id, "surf")
  expect_all_true(dir.exists(expected_dirs))
})

test_that("simulate_freesurfer_data .mgh filename matches hemi/measure/fwhmc/template", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  simulate_freesurfer_data(
    path             = tmp,
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    hemi             = "lh",
    measure          = "thickness",
    fwhmc            = "fwhm10",
    fs_template      = "fsaverage",
    verbose          = FALSE
  )
  mgh_files <- list.files(tmp, pattern = "\\.mgh$", recursive = TRUE)
  expect_all_true(grepl("lh\\.thickness\\.fwhm10\\.fsaverage\\.mgh$", mgh_files))
})

test_that("simulate_freesurfer_data returns NULL invisibly", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  out <- simulate_freesurfer_data(
    path             = tmp,
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  expect_null(out)
})

test_that("simulate_freesurfer_data is reproducible with same seed", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp1 <- withr::local_tempdir()
  tmp2 <- withr::local_tempdir()
  args <- list(
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    hemi             = "lh",
    seed             = 42,
    verbose          = FALSE
  )
  do.call(simulate_freesurfer_data, c(list(path = tmp1), args))
  do.call(simulate_freesurfer_data, c(list(path = tmp2), args))

  files1 <- sort(list.files(tmp1, pattern = "\\.mgh$", recursive = TRUE))
  files2 <- sort(list.files(tmp2, pattern = "\\.mgh$", recursive = TRUE))
  expect_equal(
    readBin(file.path(tmp1, files1[[1]]), "raw", n = 1e5),
    readBin(file.path(tmp2, files2[[1]]), "raw", n = 1e5)
  )
})

test_that("simulate_freesurfer_data errors when simulate_other_rois=FALSE and roi_associations empty", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  expect_snapshot(error = TRUE, transform = scrub_snapshot, simulate_freesurfer_data(
      path                = tmp,
      pheno               = pheno_fs,
      roi_associations    = list(),
      simulate_other_rois = FALSE,
      hemi                = "lh",
      verbose             = FALSE
    ))
})

test_that("simulate_freesurfer_data errors on negative vw_sd", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  expect_snapshot(error = TRUE, transform = scrub_snapshot, simulate_freesurfer_data(
      path             = tmp,
      pheno            = pheno_fs,
      roi_associations = list(temporalpole = c(age = 0.3)),
      hemi             = "lh",
      vw_sd            = -0.1,
      verbose          = FALSE
    ))
})

test_that("simulate_freesurfer_data vertex values are positive (pmax floor applied)", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  simulate_freesurfer_data(
    path             = tmp,
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    simulate_other_rois = TRUE,
    hemi             = "lh",
    fs_template = "fsaverage3",
    vw_mean          = 2.5,
    verbose          = FALSE
  )
  # Read back one file and check all active vertices are > 0
  first_file <- list.files(tmp, pattern = "\\.mgh$", recursive = TRUE, full.names = TRUE)[[1]]
  vals <- load_mgh(first_file)
  active_vals <- vals[vals != 0]
  expect_all_true(active_vals >= 0.001)
})

test_that("simulate_freesurfer_data writes rh files when hemi='rh'", {
  pheno_fs <- simulate_long_pheno_data(
    data_structure = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    baseline = list(age = c(mean = 10, sd = 1), sex = c(levels = c("Male", "Female"))),
    change   = list(age = c(mean = 4, sd = 0.5)),
    verbose  = FALSE
  )

  tmp <- withr::local_tempdir()
  simulate_freesurfer_data(
    path             = tmp,
    pheno            = pheno_fs,
    roi_associations = list(temporalpole = c(age = 0.3)),
    hemi             = "rh",
    verbose          = FALSE
  )
  mgh_files <- list.files(tmp, pattern = "\\.mgh$", recursive = TRUE)
  expect_all_true(grepl("^rh\\.", basename(mgh_files)))
})

test_that("simulate_freesurfer_data accepts pheno=NULL with empty roi_associations", {
  tmp <- withr::local_tempdir()
  expect_no_error(
    simulate_freesurfer_data(
      path                = tmp,
      pheno               = NULL,
      data_structure      = list(GENR = list(sessions = "01", n_subjects = 5)),
      roi_associations    = list(),
      simulate_other_rois = TRUE,
      hemi                = "lh",
      verbose             = FALSE
    )
  )
})

# ===========================================================================
# simulate_longit_dataset
# ===========================================================================

test_that("simulate_longit_dataset returns NULL invisibly", {
  tmp <- withr::local_tempdir()
  out <- simulate_longit_dataset(
    path             = tmp,
    data_structure   = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    roi_associations = list(temporalpole = c(age = 1.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  expect_null(out)
})

test_that("simulate_longit_dataset writes phenotype.csv", {
  tmp <- withr::local_tempdir()
  simulate_longit_dataset(
    path             = tmp,
    data_structure   = list(GENR = list(sessions = c("01", "02"), n_subjects = 10)),
    roi_associations = list(temporalpole = c(age = 1.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  expect_file_exists(file.path(tmp, "phenotype.csv"))
})

test_that("phenotype.csv has correct number of rows", {
  tmp <- withr::local_tempdir()
  ds  <- list(GENR = list(sessions = c("01", "02"), n_subjects = 10))
  simulate_longit_dataset(
    path             = tmp,
    data_structure   = ds,
    roi_associations = list(temporalpole = c(age = 1.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  pheno_out <- utils::read.csv(file.path(tmp, "phenotype.csv"))
  expect_equal(nrow(pheno_out), 10 * 2)   # 10 subjects × 2 sessions
})

test_that("simulate_longit_dataset writes .mgh files for both hemispheres", {
  tmp <- withr::local_tempdir()
  simulate_longit_dataset(
    path             = tmp,
    data_structure   = list(GENR = list(sessions = c("01", "02"), n_subjects = 5)),
    roi_associations = list(temporalpole = c(age = 1.3)),
    hemi             = "both",
    verbose          = FALSE
  )
  mgh_files <- list.files(tmp, pattern = "\\.mgh$", recursive = TRUE)
  lh_files  <- grep("^lh\\.", basename(mgh_files), value = TRUE)
  rh_files  <- grep("^rh\\.", basename(mgh_files), value = TRUE)
  expect_gt(length(lh_files), 0)
  expect_gt(length(rh_files), 0)
  expect_equal(length(lh_files), length(rh_files))
})

test_that("simulate_longit_dataset single hemi='lh' writes only lh files", {
  tmp <- withr::local_tempdir()
  simulate_longit_dataset(
    path             = tmp,
    data_structure   = list(GENR = list(sessions = c("01", "02"), n_subjects = 5)),
    roi_associations = list(temporalpole = c(age = 1.3)),
    hemi             = "lh",
    verbose          = FALSE
  )
  mgh_files <- list.files(tmp, pattern = "\\.mgh$", recursive = TRUE)
  expect_all_true(grepl("^lh\\.", basename(mgh_files)))
})

test_that("simulate_longit_dataset is reproducible with same seed", {
  tmp1 <- withr::local_tempdir()
  tmp2 <- withr::local_tempdir()
  args <- list(
    data_structure   = list(GENR = list(sessions = c("01", "02"), n_subjects = 5)),
    roi_associations = list(temporalpole = c(age = 1.3)),
    hemi             = "lh",
    seed             = 99,
    verbose          = FALSE
  )
  do.call(simulate_longit_dataset, c(list(path = tmp1), args))
  do.call(simulate_longit_dataset, c(list(path = tmp2), args))

  csv1 <- utils::read.csv(file.path(tmp1, "phenotype.csv"))
  csv2 <- utils::read.csv(file.path(tmp2, "phenotype.csv"))
  expect_equal(csv1, csv2)
})

test_that("simulate_longit_dataset creates path if it does not exist", {
  tmp  <- withr::local_tempdir()
  new_path <- file.path(tmp, "nested", "sim_out")
  expect_no_file(new_path)
  simulate_longit_dataset(
    path             = new_path,
    data_structure   = list(GENR = list(sessions = "01", n_subjects = 3)),
    roi_associations = list(),
    simulate_other_rois = TRUE,
    hemi             = "lh",
    verbose          = FALSE
  )
  expect_dir_exists(new_path)
})

