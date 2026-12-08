# ==============================================================================
# sum_rows_by_group
# ==============================================================================

test_that("sum_rows_by_group sums rows within groups, in group order", {
  X <- cbind(c(1, 2, 3, 4, 5), c(10, 20, 30, 40, 50))
  g <- c(1L, 2L, 1L, 3L, 2L)

  got <- verywise:::sum_rows_by_group(X, g, 3L)

  expect_equal(dim(got), c(3L, 2L))
  # group 1 = rows 1,3 | group 2 = rows 2,5 | group 3 = row 4
  expect_equal(got[, 1], c(4, 7, 4))
  expect_equal(got[, 2], c(40, 70, 40))
  expect_null(dimnames(got))
})

test_that("sum_rows_by_group orders by group number, not by label text", {
  # With >= 10 groups, character sorting would give 1, 10, 11, 2, ...
  # Row k must correspond to group k regardless.
  X <- matrix(seq_len(12), ncol = 1L)
  g <- c(1L, 10L, 11L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 12L)

  got <- verywise:::sum_rows_by_group(X, g, 12L)

  # group k holds exactly the value at the position where g == k
  for (k in 1:12) {
    expect_equal(got[k, 1], X[which(g == k), 1], info = k)
  }
})

test_that("sum_rows_by_group errors on a non-contiguous group index", {
  X <- matrix(1:4, ncol = 1L)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    verywise:::sum_rows_by_group(X, c(1L, 1L, 3L, 3L), 3L)
  )
})


test_that("compute_chol returns the upper Cholesky factor", {
  A <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3))
  R <- compute_chol(A)
  expect_equal(crossprod(R), A)
  expect_equal(R[lower.tri(R)], c(0, 0, 0))
})

test_that("compute_chol returns NULL for (nearly) singular matrices", {
  expect_null(compute_chol(matrix(c(1, 2, 2, 1), 2))) # indefinite
  expect_null(compute_chol(matrix(1, 2, 2))) # singular
  expect_null(compute_chol(diag(c(1, 1e-30)))) # near-singular
  expect_null(compute_chol(matrix(numeric(0), 0, 0)))
})

test_that("solve_chol solves A X = B", {
  A <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3))
  B <- matrix(1:6, 3)
  expect_equal(solve_chol(compute_chol(A), B), solve(A, B))
})

test_that("invert_sym_batched inverts one small matrix per vertex", {
  withr::local_seed(1)
  k <- 5
  for (q in 1:3) {
    mats <- lapply(seq_len(k), \(v) crossprod(matrix(rnorm(4 * q), 4, q)))
    S <- matrix(list(), q, q)
    for (j in seq_len(q)) {
      for (l in seq_len(q)) {
        S[[j, l]] <- vapply(mats, \(m) m[j, l], numeric(1))
      }
    }

    inv <- invert_sym_batched(S)

    for (v in seq_len(k)) {
      got <- matrix(vapply(seq_len(q * q), \(i) inv[[i]][v], numeric(1)), q, q)
      expect_equal(got, solve(mats[[v]]), info = paste("q =", q, "v =", v))
    }
  }
})

test_that("invert_sym_batched gives NA for degenerate 2 x 2 blocks", {
  S <- matrix(list(c(1, 1), c(1, 2), c(1, 2), c(1, 8)), 2, 2)
  inv <- invert_sym_batched(S)
  expect_equal(inv[[1, 1]], c(NA, 8 / 4))
})
