# ==============================================================================
# convert_faces_to_edges
# ==============================================================================

test_that("convert_faces_to_edges finds the unique undirected edges", {

  # Two triangles sharing the edge 2-3:  1-2-3 and 2-3-4
  faces <- rbind(c(1L, 2L, 3L),
                 c(2L, 3L, 4L))

  edges <- verywise:::convert_faces_to_edges(faces)

  # 1-2, 1-3, 2-3, 2-4, 3-4 -- the shared 2-3 appears once
  expect_equal(nrow(edges), 5L)
  expect_true(is.integer(edges))
  expect_equal(ncol(edges), 2L)

  # Oriented low -> high, and sorted
  expect_true(all(edges[, 1] < edges[, 2]))
  expect_equal(edges, edges[order(edges[, 1], edges[, 2]), ])

  expect_equal(paste(edges[, 1], edges[, 2], sep = "-"),
               c("1-2", "1-3", "2-3", "2-4", "3-4"))
})


test_that("convert_faces_to_edges is insensitive to face vertex order", {

  # The same triangle wound the other way must give the same edges
  a <- verywise:::convert_faces_to_edges(rbind(c(1L, 2L, 3L)))
  b <- verywise:::convert_faces_to_edges(rbind(c(3L, 2L, 1L)))

  expect_equal(a, b)
})


# ==============================================================================
# get_mesh_edges
# ==============================================================================

test_that("get_mesh_edges returns the shipped fsaverage3 mesh without FreeSurfer", {

  # fsaverage3 edge lists ship with the package, so this must work with no
  # FreeSurfer installation and without `freesurferformats`
  withr::local_envvar(FREESURFER_HOME = "")

  for (hemi in c("lh", "rh")) {

    edges <- get_mesh_edges("fsaverage3", hemi, verbose = FALSE)

    expect_true(is.matrix(edges))
    expect_true(is.integer(edges))
    expect_equal(ncol(edges), 2L)

    # fsaverage3 is the 3rd icosphere subdivision: V = 10*4^3 + 2 = 642,
    # E = 30*4^3 = 1920
    expect_equal(nrow(edges), 1920L)
    expect_equal(max(edges), count_vertices("fsaverage3"))
    expect_equal(min(edges), 1L)

    # Every edge within range and no duplicates
    expect_false(anyDuplicated(paste(edges[, 1], edges[, 2])) > 0)
  }
})


test_that("the shipped mesh is a valid closed surface", {

  # Euler characteristic of a triangulated sphere: V - E + F = 2.
  # fsaverage3 has 1280 faces.
  edges <- get_mesh_edges("fsaverage3", "lh", verbose = FALSE)

  expect_equal(count_vertices("fsaverage3") - nrow(edges) + 1280L, 2L)
})


test_that("get_mesh_edges rejects unknown templates", {
  expect_error(get_mesh_edges("fsaverage99", "lh", verbose = FALSE),
               regexp = "Unknown FreeSurfer template")
})


test_that("get_mesh_edges errors informatively when the surface is missing", {

  # A template that is not shipped, with nowhere to read it from
  skip_if_not_installed("freesurferformats")

  expect_error(
    get_mesh_edges("fsaverage5", "lh", FS_HOME = tempfile("nope"),
                  cache_dir = withr::local_tempdir(), verbose = FALSE),
    regexp = "Could not find")
})


test_that("get_mesh_edges caches a parsed mesh and reuses it", {

  fs_home <- skip_if_no_freesurfer()
  skip_if_not_installed("freesurferformats")

  cache <- withr::local_tempdir()

  # fsaverage4 is not shipped, so this has to parse the surface
  first <- get_mesh_edges("fsaverage4", "lh", FS_HOME = fs_home,
                         cache_dir = cache, verbose = FALSE)

  cached_file <- file.path(cache, "lh.fsaverage4.edges.rds")
  expect_true(file.exists(cached_file))

  # fsaverage4: V = 10*4^4 + 2 = 2562, E = 30*4^4 = 7680
  expect_equal(nrow(first), 7680L)

  # Second call comes from the cache and must be identical
  second <- get_mesh_edges("fsaverage4", "lh", FS_HOME = fs_home,
                          cache_dir = cache, verbose = FALSE)
  expect_identical(first, second)

  # ... and must not need FreeSurfer any more
  withr::local_envvar(FREESURFER_HOME = "")
  third <- get_mesh_edges("fsaverage4", "lh", FS_HOME = "",
                         cache_dir = cache, verbose = FALSE)
  expect_identical(first, third)
})


test_that("get_mesh_edges matches the full fsaverage mesh dimensions", {

  fs_home <- skip_if_no_freesurfer()
  skip_if_not_installed("freesurferformats")

  edges <- get_mesh_edges("fsaverage", "lh", FS_HOME = fs_home, verbose = FALSE)

  # 7th icosphere subdivision: V = 10*4^7 + 2 = 163842, E = 30*4^7 = 491520
  expect_equal(nrow(edges), 491520L)
  expect_equal(max(edges), count_vertices("fsaverage"))
})


# ==============================================================================
# create_mesh_edges: the generator behind inst/extdata/mesh_edges
# ==============================================================================

test_that("create_mesh_edges reproduces the shipped fsaverage3 edge lists", {

  fs_home <- skip_if_no_freesurfer()
  skip_if_not_installed("freesurferformats")

  out <- withr::local_tempdir()

  for (hemi in c("lh", "rh")) {

    path <- create_mesh_edges(freesurfer_home = fs_home,
                              fs_template = "fsaverage3",
                              hemi = hemi,
                              outp_path = out)

    # The shipped file is what `get_mesh_edges()` short-circuits to, so if these
    # ever diverge the provenance documented in the README is wrong
    expect_identical(readRDS(path),
                     get_mesh_edges("fsaverage3", hemi, verbose = FALSE))
  }
})


test_that("create_mesh_edges rejects an unknown template or missing surface", {

  out <- withr::local_tempdir()
  skip_if_not_installed("freesurferformats")

  expect_error(
    create_mesh_edges(fs_template = "fsaverage99", hemi = "lh",
                      outp_path = out),
    "Unknown FreeSurfer template")

  expect_error(
    create_mesh_edges(freesurfer_home = out,   # empty: no subjects/ in it
                      fs_template = "fsaverage3", hemi = "lh",
                      outp_path = out),
    "Surface not found")
})
