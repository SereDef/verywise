# Create small example FBMs
test_that("convert_to_mgh writes correct output for basic stats", {
  withr::local_seed(42)
  withr::local_options(bigstatsr.downcast.warning = FALSE)
  n_verts <- 10
  n_terms <- 3
  n_obsvt <- 10
  mat_type <- "float"
  coefs <- c(1.5, 2.5, 0.00000001)
  ses <- c(0.2, 0.01, 2)
  ps <- c(1, 0.00001, 0.00000000000000000000001)
  resids <- rnorm(n_obsvt)
  logps <- -1 * log10(ps)
  vw_results <- list(
    coef = bigstatsr::FBM(
      nrow = n_terms,
      ncol = n_verts,
      type = mat_type,
      init = rep(coefs, n_verts)
    ),
    se = bigstatsr::FBM(
      nrow = n_terms,
      ncol = n_verts,
      type = mat_type,
      init = rep(ses, n_verts)
    ),
    p = bigstatsr::FBM(
      nrow = n_terms,
      ncol = n_verts,
      type = mat_type,
      init = rep(ps, n_verts)
    ),
    resid = bigstatsr::FBM(
      nrow = n_obsvt,
      ncol = n_verts,
      type = mat_type,
      init = rep(resids, n_verts)
    )
  )

  tmpdir <- withr::local_tempdir()
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)

  result_path <- file.path(tmpdir, "stats/hemi.measure")

  # Mock fbm2mgh to capture calls instead of writing .mgh
  called <- list()
  mock_fbm2mgh <- function(fbm, fnames, mode) {
    called <<- append(
      called,
      list(list(fnames = fnames, mode = mode, data = fbm[]))
    )
    invisible(NULL)
  }

  # Run with mock
  with_mocked_bindings(
    fbm2mgh = mock_fbm2mgh,
    convert_to_mgh(vw_results, result_path, fixed_terms = 1:n_terms)
  )

  # Check that residuals use correct mode
  resid_call <- called[[which(vapply(
    called,
    function(x) {
      any(
        grepl("residuals.mgh", x$fnames)
      )
    },
    logical(1)
  ))]]
  expect_equal(resid_call$mode, "allrows.1file")

  # Check that coef and se are untransformed
  coef_call <- called[[which(vapply(
    called,
    function(x) {
      any(
        grepl("coef", x$fnames)
      )
    },
    logical(1)
  ))]]
  expected <- matrix(rep(coefs, n_verts), nrow = n_terms)
  expect_equal(coef_call$data, expected)

  # Check that -log10p transformation works
  log10p_call <- called[[which(vapply(
    called,
    function(x) {
      any(
        grepl("-log10p", x$fnames)
      )
    },
    logical(1)
  ))]]
  expected <- matrix(rep(logps, n_verts), nrow = n_terms)
  expect_equal(log10p_call$data, expected, tolerance = 1e-10)
})

# ==============================================================================

test_that("convert_to_mgh applies FDR correction per term, not pooled", {
  withr::local_options(bigstatsr.downcast.warning = FALSE)

  n_v <- 500
  n_t <- 3

  # Term 1 is a "nuisance" term that is hugely significant everywhere (think
  # intercept or scanner), terms 2 and 3 are null-ish. Pooling the three into
  # a single BH ranking lets term 1 drag terms 2 and 3 down to significance.
  set.seed(1)
  pmat <- rbind(
    rep(1e-300, n_v),
    seq(0.001, 1, length.out = n_v),
    seq(0.002, 1, length.out = n_v)
  )

  p_fbm <- bigstatsr::FBM(nrow = n_t, ncol = n_v, type = "float")
  p_fbm[] <- pmat

  tmpdir <- withr::local_tempdir()
  result_path <- file.path(tmpdir, "lh.thickness")

  called <- list()
  mock_fbm2mgh <- function(fbm, fnames, mode) {
    called <<- append(called, list(list(fnames = fnames, data = fbm[])))
    invisible(NULL)
  }

  with_mocked_bindings(
    fbm2mgh = mock_fbm2mgh,
    convert_to_mgh(
      list(p = p_fbm),
      result_path,
      fixed_terms = 1:n_t,
      stat_names = "fdr",
      verbose = FALSE
    )
  )

  fdr <- called[[which(vapply(
    called,
    function(x) {
      any(
        grepl("fdr", x$fnames)
      )
    },
    logical(1)
  ))]]$data

  # Each row must equal BH applied to that row alone
  expected <- t(apply(pmat, 1, stats::p.adjust, method = "BH"))
  expect_equal(fdr, expected, tolerance = 1e-6)

  # Every row's q-values must be >= its raw p-values. This is the invariant
  # that pooling breaks: BH can only ever shrink significance within a term.
  expect_all_true(as.vector(fdr >= pmat - 1e-6))

  # And the null-ish terms must not be rescued by term 1
  expect_gt(min(fdr[2, ]), 0.05)
  expect_gt(min(fdr[3, ]), 0.05)
})

test_that("convert_to_mgh hands the result backing files back instead of deleting them", {
  tmpdir <- withr::local_tempdir()
  result_path <- file.path(tmpdir, "lh.area")
  res <- list(
    coef = bigstatsr::FBM(
      2,
      5,
      init = 1,
      backingfile = file.path(tmpdir, "lh.area.coef")
    ),
    p = bigstatsr::FBM(
      2,
      5,
      init = 0.5,
      backingfile = file.path(tmpdir, "lh.area.p")
    )
  )

  bk <- convert_to_mgh(
    res,
    result_path,
    fixed_terms = c("a", "b"),
    stat_names = c("coef", "p", "-log10p", "fdr"),
    verbose = FALSE
  )

  expect_setequal(bk, c(res$coef$backingfile, res$p$backingfile))
  expect_all_true(file.exists(bk))
  # The returned FBMs are still usable, e.g. by later parallel steps
  expect_equal(res$p[1, ], rep(0.5, 5), tolerance = 1e-6)
  # Scratch FBMs for the transformed p-values are removed straight away
  expect_length(list.files(tmpdir, pattern = "(log10p|fdr)\\.bk$"), 0)
  expect_file_exists(paste0(result_path, ".stack1.-log10p.mgh"))
})


test_that("write_mgh and load_mgh round-trip vertex values", {
  path <- withr::local_tempfile(fileext = ".mgh")
  x <- c(-1.5, 0, 2.25, 1e3)

  write_mgh(as_mgh(x), path)

  expect_equal(load_mgh(path), x)
  vol <- load_mgh(path, as_vector = FALSE)
  expect_equal(vol$x, x)
  expect_equal(vol$ndim1, length(x))
  expect_equal(
    c(vol$ndim2, vol$ndim3, vol$nframes, vol$type),
    c(1L, 1L, 1L, 3L)
  )
})

test_that("write_mgh stores integer vectors (e.g. cluster labels) as floats", {
  path <- withr::local_tempfile(fileext = ".mgh")
  x <- c(0L, 1L, 2L, 7L)

  write_mgh(as_mgh(x), path)

  expect_equal(load_mgh(path), c(0, 1, 2, 7))
})

test_that("as_mgh builds an MGH-like list and rejects non-vectors", {
  vol <- as_mgh(1:3)
  expect_named(
    vol,
    c("x", "v", "ndim1", "ndim2", "ndim3", "nframes", "type", "dof")
  )
  expect_equal(vol$ndim1, 3L)

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    as_mgh(matrix(1:4, 2))
  )
})

test_that("write_mask_mgh writes a 0/1 mask over the whole template", {
  path <- withr::local_tempfile(fileext = ".mgh")

  write_mask_mgh(c(1, 5, 642), fs_template = "fsaverage3", file_name = path)

  mask <- load_mgh(path)
  expect_length(mask, 642)
  expect_equal(which(mask == 1), c(1, 5, 642))
  expect_setequal(unique(mask), c(0, 1))
})

test_that("convert_to_mgh() FDR counts the cortex mask vertices only", {
  withr::local_dir(withr::local_tempdir())
  n_verts <- 642L
  mask <- get_fdr_mask("lh", "fsaverage3", n_verts)
  expect_equal(
    sum(mask),
    sum(readRDS(system.file(
      "extdata",
      "cortex_mask",
      "lh.fsaverage3.cortex.mask.rds",
      package = "verywise"
    )))
  )

  withr::local_seed(1)
  p <- matrix(stats::runif(n_verts)^3, nrow = 1)
  p_fbm <- bigstatsr::FBM(
    1,
    n_verts,
    init = p,
    backingfile = file.path(getwd(), "res.p")
  )
  convert_to_mgh(
    list(p = p_fbm),
    file.path(getwd(), "lh.thickness"),
    fixed_terms = "age",
    stat_names = "fdr",
    hemi = "lh",
    fs_template = "fsaverage3",
    verbose = FALSE
  )
  q <- as.numeric(load_mgh("lh.thickness.stack1.fdr.mgh"))

  expected <- rep(1, n_verts)
  expected[mask] <- stats::p.adjust(p[mask], method = "BH")
  expect_equal(q, expected, tolerance = 1e-6)

  # Without a template (e.g. voxels) every element counts
  expect_equal(get_fdr_mask(NULL, NULL, 5L), rep(TRUE, 5))
  expect_equal(get_fdr_mask("lh", "not_a_template", 5L), rep(TRUE, 5))
})
