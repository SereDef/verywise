test_that("resolve_ss_dir saves next to the results unless told otherwise", {
  outp_dir <- withr::local_tempdir()

  expect_equal(
    resolve_ss_dir(FALSE, outp_dir),
    list(dir = file.path(outp_dir, "ss"), save = FALSE)
  )
  expect_equal(
    resolve_ss_dir(TRUE, outp_dir),
    list(dir = file.path(outp_dir, "ss"), save = TRUE)
  )

  custom <- file.path(withr::local_tempdir(), "my_ss")
  res <- resolve_ss_dir(custom, outp_dir)
  expect_true(res$save)
  expect_dir_exists(res$dir)
})

test_that("match_rows reorders the phenotype to the super-subject rows", {
  ss_dir <- withr::local_tempdir()
  ss_file <- file.path(ss_dir, "lh.area.fsaverage3.supersubject.bk")
  writeLines(c("b", "c", "a"), file.path(ss_dir, "lh.area.ss.rownames.csv"))
  pheno <- data.frame(folder_id = c("a", "b", "c"), x = 1:3)

  expect_equal(match_rows(ss_file, pheno, c("b", "c", "a")), pheno)

  out <- suppressMessages(match_rows(ss_file, pheno, pheno$folder_id))
  expect_equal(out$folder_id, c("b", "c", "a"))
  expect_equal(out$x, c(2L, 3L, 1L))

  # Lists of imputed datasets are reordered the same way
  out_list <- suppressMessages(match_rows(
    ss_file,
    list(pheno, pheno),
    pheno$folder_id
  ))
  expect_equal(out_list[[2]]$x, c(2L, 3L, 1L))
})

test_that("select_vertices drops non-cortical vertices and vertices with zeros", {
  ss <- bigstatsr::FBM(3, 642, init = 1)
  ss[1, 10] <- 0

  res <- select_vertices(
    ss,
    hemi = "lh",
    fs_template = "fsaverage3",
    chunk_size = 100,
    verbose = FALSE
  )

  cortex <- mask_cortex("lh", "fsaverage3")
  expect_equal(res$n_verts, 642)
  expect_equal(res$good_verts, setdiff(which(cortex), 10))

  all_verts <- select_vertices(
    ss,
    "lh",
    "fsaverage3",
    apply_cortical_mask = FALSE,
    verbose = FALSE
  )
  expect_equal(all_verts$good_verts, setdiff(1:642, 10))
})
