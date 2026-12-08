# ==============================================================================
# get_pval_transforms
# ==============================================================================

test_that("get_pval_transforms maps strategies to the extra output maps", {
  # FDR needs its own adjusted map
  expect_equal(get_pval_transforms("fdr"), "fdr")
  # both cluster-wise methods read the -log10(p) map, and only need it once
  expect_equal(get_pval_transforms("mcz"), "-log10p")
  expect_equal(get_pval_transforms("rft"), "-log10p")
  expect_equal(get_pval_transforms(c("mcz", "rft")), "-log10p")
  # combinations
  expect_equal(get_pval_transforms(c("fdr", "rft")), c("-log10p", "fdr"))
  expect_equal(get_pval_transforms(c("fdr", "mcz", "rft")), c("-log10p", "fdr"))
  # tfce builds its own maps from the permutation null
  expect_equal(get_pval_transforms("tfce"), character(0))
})

