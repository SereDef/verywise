test_that("setup_freesurfer() errors clearly without FREESURFER_HOME", {
  withr::local_envvar(FREESURFER_HOME = "")
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    setup_freesurfer(NULL, verbose = FALSE)
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    setup_freesurfer("", verbose = FALSE)
  )
})

test_that("setup_freesurfer() rejects a directory that is not FreeSurfer", {
  not_fs <- withr::local_tempdir(pattern = "with space")
  expect_snapshot(
    error = TRUE,
    setup_freesurfer(not_fs, verbose = FALSE),
    transform = \(x) gsub(not_fs, "<dir>", x, fixed = TRUE)
  )
})

test_that("setup_freesurfer() accepts a FreeSurfer path containing spaces", {
  fs_home <- skip_if_no_freesurfer()
  linked <- file.path(withr::local_tempdir(pattern = "fs home"), "freesurfer")
  file.symlink(fs_home, linked)
  withr::local_envvar(
    FREESURFER_HOME = Sys.getenv("FREESURFER_HOME"),
    PATH = Sys.getenv("PATH"),
    SUBJECTS_DIR = Sys.getenv("SUBJECTS_DIR", NA)
  )
  expect_no_error(setup_freesurfer(linked, verbose = FALSE))
  expect_equal(Sys.getenv("FREESURFER_HOME"), linked)
})


test_that("setup_freesurfer() sources the setup script with a portable shell call", {
  # A stand-in FreeSurfer home (with a space in its path) whose setup script
  # only succeeds when it is sourced correctly
  fs_home <- file.path(withr::local_tempdir(pattern = "fake fs"), "freesurfer")
  dir.create(fs_home)
  writeLines("true", file.path(fs_home, "SetUpFreeSurfer.sh"))
  withr::local_envvar(
    FREESURFER_HOME = NA,
    SUBJECTS_DIR = NA,
    PATH = Sys.getenv("PATH")
  )

  expect_no_error(setup_freesurfer(fs_home, verbose = FALSE))
  expect_equal(Sys.getenv("FREESURFER_HOME"), fs_home)
  expect_equal(Sys.getenv("SUBJECTS_DIR"), file.path(fs_home, "subjects"))
  expect_contains(
    strsplit(Sys.getenv("PATH"), ":")[[1]],
    file.path(fs_home, "bin")
  )

  # PATH is not extended twice
  setup_freesurfer(fs_home, verbose = FALSE)
  expect_equal(
    sum(strsplit(Sys.getenv("PATH"), ":")[[1]] == file.path(fs_home, "bin")),
    1
  )
})

test_that("setup_freesurfer() errors when the setup script fails", {
  fs_home <- withr::local_tempdir(pattern = "fake fs")
  writeLines("exit 1", file.path(fs_home, "SetUpFreeSurfer.sh"))

  expect_snapshot(
    error = TRUE,
    setup_freesurfer(fs_home, verbose = FALSE),
    transform = \(x) gsub(fs_home, "<dir>", x, fixed = TRUE)
  )
})
