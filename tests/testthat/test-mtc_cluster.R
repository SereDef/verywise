test_that("find_csd_table locates the simulation tables correctly", {
  fs_home <- skip_if_no_freesurfer()

  # Present for fsaverage at every integer smoothness 1-30
  expect_true(
    verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10)$available
  )
  expect_true(
    verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 1)$available
  )

  # Absent for the downsampled templates
  expect_false(
    verywise:::find_csd_table(fs_home, "fsaverage5", "lh", fwhm = 10)$available
  )

  # Absent for a threshold FreeSurfer ships no table for
  expect_false(
    verywise:::find_csd_table(
      fs_home,
      "fsaverage",
      "lh",
      fwhm = 10,
      mcz_thr = 25
    )$available
  )

  # A non-integer smoothness is rounded, not truncated: 10.9 -> fwhm11
  expect_match(
    verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10.9)$file,
    "fwhm11"
  )
  expect_match(
    verywise:::find_csd_table(fs_home, "fsaverage", "lh", fwhm = 10.4)$file,
    "fwhm10"
  )
})
