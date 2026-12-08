# A tiny hand-checkable mesh:
#   1-2-3 form a triangle, 5-6 are joined, 4 and 7 are isolated.
# Note vertex 7 is deliberately ABOVE the highest index in `edges`.
tiny_edges <- cbind(c(1L, 2L, 1L, 5L),
                    c(2L, 3L, 3L, 6L))

# ==============================================================================
# vw_clusters
# ==============================================================================

test_that("vw_clusters labels connected components", {

  skip_if_not_installed("igraph")

  cl <- vw_clusters(c(1, 1, 1, 0, 1, 1, 1), tiny_edges, n_verts = 7)

  expect_equal(cl$label, c(1L, 1L, 1L, 0L, 2L, 2L, 3L))
  expect_equal(cl$size, c(3L, 2L, 1L))
})


test_that("vw_clusters labels vertices above the highest edge index", {

  skip_if_not_installed("igraph")

  # Building the graph from the edge list alone would silently drop vertex 7,
  # because no surviving edge mentions it. It is in the mask, so it must still
  # get a (size 1) cluster.
  cl <- vw_clusters(c(0, 0, 0, 0, 0, 0, 1), tiny_edges, n_verts = 7)

  expect_equal(cl$label[7], 1L)
  expect_equal(cl$size, 1L)
  expect_equal(sum(cl$label > 0), 1L)
})


test_that("vw_clusters handles empty and full masks", {

  skip_if_not_installed("igraph")

  none <- vw_clusters(rep(0, 7), tiny_edges, n_verts = 7)
  expect_equal(none$label, integer(7))
  expect_length(none$size, 0L)

  all_in <- vw_clusters(rep(1, 7), tiny_edges, n_verts = 7)
  # triangle (3), pair (2), and the two isolated vertices (1 each)
  expect_equal(sort(all_in$size, decreasing = TRUE), c(3L, 2L, 1L, 1L))
  expect_true(all(all_in$label > 0))
})


test_that("vw_clusters treats NA and 0 as outside the mask", {

  skip_if_not_installed("igraph")

  cl <- vw_clusters(c(NA, 1, 1, 0, 0, 0, 0), tiny_edges, n_verts = 7)
  expect_equal(cl$label, c(0L, 1L, 1L, 0L, 0L, 0L, 0L))
  expect_equal(cl$size, 2L)
})


test_that("vw_clusters returns the surviving edges for re-use", {

  skip_if_not_installed("igraph")

  cl <- vw_clusters(c(1, 1, 1, 0, 0, 0, 0), tiny_edges, n_verts = 7)

  # Only the three triangle edges have both endpoints in the mask
  expect_equal(nrow(cl$edges), 3L)
  expect_true(all(cl$edges <= 3L))

  # Feeding them back in must give the same answer, which is what makes the
  # ascending-threshold loop in vw_tfce() valid
  again <- vw_clusters(c(1, 1, 1, 0, 0, 0, 0), cl$edges, n_verts = 7)
  expect_equal(again$label, cl$label)
  expect_equal(again$size, cl$size)
})


test_that("vw_clusters never mixes in-mask and out-of-mask vertices", {

  skip_if_not_installed("igraph")

  # Vertex 2 is out of the mask, so 1 and 3 must stay separate even though
  # 1-2 and 2-3 are edges... except 1-3 is also an edge here, so they join
  cl <- vw_clusters(c(1, 0, 1, 0, 0, 0, 0), tiny_edges, n_verts = 7)
  expect_equal(cl$label[2], 0L)
  expect_equal(cl$size, 2L) # joined via the 1-3 edge, not through vertex 2

  # Remove the 1-3 shortcut: now they must be two singletons
  no_shortcut <- tiny_edges[-3L, , drop = FALSE]
  cl2 <- vw_clusters(c(1, 0, 1, 0, 0, 0, 0), no_shortcut, n_verts = 7)
  expect_equal(sort(cl2$size), c(1L, 1L))
})


# ==============================================================================
# compute_tfce_dh
# ==============================================================================

test_that("compute_tfce_dh divides the largest absolute statistic into n_steps", {
  expect_equal(compute_tfce_dh(c(-4, 1, 2), n_steps = 100), 0.04)
  expect_equal(compute_tfce_dh(c(0, 10), n_steps = 50), 0.2)
  # non-finite values are ignored
  expect_equal(compute_tfce_dh(c(NA, Inf, 5), n_steps = 10), 0.5)
})


test_that("compute_tfce_dh errors on a degenerate map", {
  # NOTE: match a fragment with no space in it. `cli` hard-wraps messages at
  # the console width, so "nothing to integrate" matches at some widths and
  # not others -- which passes locally and fails on CI's 80-column terminal.
  expect_error(compute_tfce_dh(rep(0, 10)), regexp = "empty or constant")
  expect_error(compute_tfce_dh(rep(NA_real_, 10)), regexp = "empty or constant")
})


# ==============================================================================
# vw_tfce
# ==============================================================================

test_that("vw_tfce matches a hand-computed integral on one cluster", {

  skip_if_not_installed("igraph")

  # Triangle of three connected vertices, all t = 3. With dh = 1 the
  # thresholds are h = 1, 2, 3; at each one all three survive as a cluster of
  # size 3, contributing size^E * h^H * dh = 3 * h^2.
  #   total = 3*1 + 3*4 + 3*9 = 42
  tri <- cbind(c(1L, 2L, 1L), c(2L, 3L, 3L))

  tfce <- vw_tfce(c(3, 3, 3), tri, n_verts = 3, E = 1, H = 2, dh = 1, tail = 1)

  expect_equal(tfce, c(42, 42, 42))
})


test_that("vw_tfce handles isolated vertices as clusters of size one", {

  skip_if_not_installed("igraph")

  # Two unconnected vertices at t = 2, dh = 1 -> h = 1, 2
  #   each: 1*1 + 1*4 = 5
  no_edges <- cbind(integer(0), integer(0))
  storage.mode(no_edges) <- "integer"

  tfce <- vw_tfce(c(2, 2), no_edges, n_verts = 2, E = 1, H = 2, dh = 1, tail = 1)

  expect_equal(tfce, c(5, 5))
})


test_that("vw_tfce keeps the sign of the input and respects `tail`", {

  skip_if_not_installed("igraph")

  tri <- cbind(c(1L, 2L, 1L), c(2L, 3L, 3L))
  stat <- c(3, 3, -3)

  both <- vw_tfce(stat, tri, n_verts = 3, dh = 1, tail = 2)
  pos  <- vw_tfce(stat, tri, n_verts = 3, dh = 1, tail = 1)
  neg  <- vw_tfce(stat, tri, n_verts = 3, dh = 1, tail = -1)

  # Enhanced values take the sign of the statistic
  expect_true(all(both[1:2] > 0))
  expect_true(both[3] < 0)

  # One-sided runs ignore the other direction entirely
  expect_equal(pos[3], 0)
  expect_equal(neg[1:2], c(0, 0))

  # And two-sided is the sum of the two one-sided passes
  expect_equal(both, pos + neg)
})


test_that("vw_tfce scales as c^(H+1) when the map is rescaled", {

  skip_if_not_installed("igraph")

  edges <- get_mesh_edges("fsaverage3", "lh", verbose = FALSE)
  set.seed(42)
  stat <- rnorm(642)

  a <- vw_tfce(stat, edges, dh = compute_tfce_dh(stat), H = 2)

  # Scaling the statistic scales the thresholds *and* dh by the same factor,
  # so the surviving sets (hence cluster sizes) are unchanged and every
  # contribution picks up c^H * c.
  #
  # This is a sharp test of the threshold grid: it only holds if the *number*
  # of integration steps is identical for both maps. Accumulating `h + dh`
  # instead of multiplying lets round-off add or drop a step, which showed up
  # here as a single vertex differing by one step's contribution.
  for (cc in c(0.5, 2, 3, 7, 100)) {
    b <- vw_tfce(cc * stat, edges, dh = compute_tfce_dh(cc * stat), H = 2)
    expect_equal(b, a * cc^3, tolerance = 1e-10,
                 info = paste("scale factor", cc))
  }
})


test_that("vw_tfce takes a deterministic number of integration steps", {

  skip_if_not_installed("igraph")

  tri <- cbind(c(1L, 2L, 1L), c(2L, 3L, 3L))

  # max = 3 and dh = 3/100 gives exactly 100 steps, each contributing
  # 3 * h^2 * dh with h = i*dh, so the total is 3 * dh^3 * sum(i^2)
  dh <- 3 / 100
  expected <- 3 * dh^3 * sum((1:100)^2)

  expect_equal(vw_tfce(c(3, 3, 3), tri, n_verts = 3, E = 1, H = 2, dh = dh,
                       tail = 1),
               rep(expected, 3))
})


test_that("vw_tfce treats non-finite statistics as outside the mask", {

  skip_if_not_installed("igraph")

  tri <- cbind(c(1L, 2L, 1L), c(2L, 3L, 3L))

  clean <- vw_tfce(c(3, 3, 0), tri, n_verts = 3, dh = 1, tail = 1)
  dirty <- vw_tfce(c(3, 3, NA), tri, n_verts = 3, dh = 1, tail = 1)

  expect_equal(dirty, clean)
  expect_equal(dirty[3], 0)
})


test_that("vw_tfce requires an explicit, positive dh", {

  skip_if_not_installed("igraph")

  tri <- cbind(c(1L, 2L, 1L), c(2L, 3L, 3L))

  expect_error(vw_tfce(c(1, 1, 1), tri, n_verts = 3), regexp = "dh")
  expect_error(vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = 0), regexp = "dh")
  expect_error(vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = -1), regexp = "dh")
})


test_that("vw_tfce rejects an invalid tail", {
  skip_if_not_installed("igraph")
  tri <- cbind(c(1L, 2L, 1L), c(2L, 3L, 3L))
  expect_error(vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = 1, tail = 0),
               regexp = "tail")
})


# ==============================================================================
# compute_perm_pvalue
# ==============================================================================

test_that("compute_perm_pvalue matches a brute-force count", {

  set.seed(11)
  null_max <- abs(rnorm(200, 2, 1))
  observed <- rnorm(500, 0, 2)

  fast <- compute_perm_pvalue(observed, null_max)
  slow <- vapply(abs(observed),
                 function(o) (1 + sum(null_max >= o)) / (1 + length(null_max)),
                 numeric(1))

  expect_equal(fast, slow)
})


test_that("compute_perm_pvalue never returns zero and counts ties as extreme", {

  # More extreme than every permutation -> the resolution limit, not 0
  expect_equal(compute_perm_pvalue(99, c(5, 5, 1, 1)), 1 / 5)

  # Exactly equal to two permutations -> those count as "at least as extreme"
  expect_equal(compute_perm_pvalue(5, c(5, 5, 1, 1)), 3 / 5)

  # Less extreme than all of them -> 1
  expect_equal(compute_perm_pvalue(0, c(5, 5, 1, 1)), 1)

  # Bounded for any input
  p <- compute_perm_pvalue(rnorm(100), abs(rnorm(50)))
  expect_true(all(p >= 1 / 51 & p <= 1))
})


test_that("compute_perm_pvalue uses the absolute value (two-sided)", {
  expect_equal(compute_perm_pvalue(-7, c(5, 1)), compute_perm_pvalue(7, c(5, 1)))
})


# ==============================================================================
# tfce_control
# ==============================================================================

test_that("tfce_control carries sensible defaults", {

  ctl <- tfce_control(terms = "age")

  expect_s3_class(ctl, "tfce_control")
  expect_equal(ctl$terms, "age")
  expect_equal(ctl$nperm, 1000L)
  expect_equal(ctl$tail, 2L)
  expect_equal(ctl$E, 1)
  expect_equal(ctl$H, 2)
  expect_equal(ctl$n_steps, 100L)
  expect_equal(ctl$p, 0.05)
})


test_that("tfce_control validates its arguments", {

  expect_error(tfce_control(terms = 1), regexp = "character vector")
  expect_error(tfce_control(terms = character(0)), regexp = "character vector")
  expect_error(tfce_control(terms = NA_character_), regexp = "character vector")

  expect_error(tfce_control(terms = "a", nperm = 0))
  expect_error(tfce_control(terms = "a", nperm = 10.5))
  expect_error(tfce_control(terms = "a", tail = 3))
  expect_error(tfce_control(terms = "a", n_steps = 1))
  expect_error(tfce_control(terms = "a", p = 1.5))

  # Duplicated terms are collapsed
  expect_equal(tfce_control(terms = c("a", "a", "b"))$terms, c("a", "b"))
})


test_that("tfce_control warns when nperm cannot resolve p", {

  # 20 permutations cannot produce a p-value below 1/21 = 0.048, so a
  # threshold of 0.01 is unreachable
  expect_message(tfce_control(terms = "a", nperm = 20, p = 0.01),
                 regexp = "cannot resolve")

  # ... but the default pairing is fine
  expect_silent(tfce_control(terms = "a", nperm = 1000, p = 0.05))
})


# ==============================================================================
# check_tfce_control
# ==============================================================================

test_that("check_tfce_control rejects missing or malformed settings", {

  expect_error(
    check_tfce_control(NULL, fs_template = "fsaverage3", hemi = "lh",
                       verbose = FALSE),
    regexp = "no .*tfce_control.* was given|tfce_control")

  expect_error(
    check_tfce_control(list(terms = "age"), fs_template = "fsaverage3",
                       hemi = "lh", verbose = FALSE),
    regexp = "tfce_control")

  expect_error(
    check_tfce_control(tfce_control(), fs_template = "fsaverage3",
                       hemi = "lh", verbose = FALSE),
    regexp = "does not name any term")
})


test_that("check_tfce_control passes a valid object through", {

  skip_if_not_installed("igraph")

  ctl <- tfce_control(terms = "age", nperm = 10, p = 0.5)

  expect_equal(
    check_tfce_control(ctl, fs_template = "fsaverage3", hemi = "lh",
                       verbose = FALSE),
    ctl)
})
