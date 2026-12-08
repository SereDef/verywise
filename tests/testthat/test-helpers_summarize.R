test_that("compute_median_range returns rounded min, median and max", {
  expect_equal(compute_median_range(c(1.234, NA, 5.678, 3.333), digits = 1),
               list(min = 1.2, median = 3.3, max = 5.7))
})

test_that("read_cluster_summary names columns from the mri_surfcluster header", {
  path <- withr::local_tempfile(fileext = ".summary")
  writeLines(c("# some preamble",
               "# ClusterNo  Max   VtxMax",
               "   1        4.5   120",
               "   2       -3.2    17"), path)

  tab <- read_cluster_summary(path)
  expect_named(tab, c("ClusterNo", "Max", "VtxMax"))
  expect_equal(tab$Max, c(4.5, -3.2))
})

test_that("read_cluster_summary falls back to unnamed columns", {
  path <- withr::local_tempfile(fileext = ".summary")
  writeLines(c("# ClusterNo Max", "1 4.5 120"), path)

  expect_snapshot(tab <- read_cluster_summary(path),
                  transform = \(x) gsub(basename(path), "<file>", x, fixed = TRUE))
  expect_equal(ncol(tab), 3)
})
