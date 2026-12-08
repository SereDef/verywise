# ==============================================================================
# Permutations (TFCE): Freedman-Lane with the reduced model y ~ covariates

test_that("permuted t-maps equal naive Freedman-Lane refits", {
  td <- make_bx_data(n = 60, k = 6)
  f <- bmi ~ vw_thickness + age + sex

  data_list <- list(td$pheno, transform(td$pheno, bmi = bmi + 0.1 * age))

  withr::local_seed(2)
  pm <- make_perm_matrix(60, 8)

  for (w in list(NULL, "w")) {
    tpl <- precompile_lm(f, data_list, weights = w, verbose = FALSE)
    perm_fun <- make_perm_fun(tpl, k = tpl$brain_cols, perm = pm)

    got <- perm_fun(td$Y, seq_len(ncol(td$Y)))
    ref <- naive_bx_perm(f, data_list, td$Y, perm = pm$perm, weights = w)

    expect_equal(got, ref, tolerance = 1e-8, info = paste("weights:", w))
  }
})

test_that("permutations refuse non-brain terms and brain interactions", {
  d <- make_bx_data()$pheno
  pm <- make_perm_matrix(nrow(d), 5)

  tpl <- precompile_lm(bmi ~ vw_thickness + age, list(d), verbose = FALSE)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    make_perm_fun(tpl, k = 3L, perm = pm)
  )

  tpl2 <- precompile_lm(bmi ~ vw_thickness * sex, list(d), verbose = FALSE)
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    make_perm_fun(tpl2, k = 2L, perm = pm)
  )
})

# ==============================================================================
# make_perm_matrix
# ==============================================================================

test_that("make_perm_matrix draws permutations and their inverses", {
  set.seed(1)
  pm <- make_perm_matrix(n_obs = 12, nperm = 7)

  expect_equal(dim(pm$perm), c(7L, 12L))
  expect_equal(dim(pm$inv), c(7L, 12L))

  for (i in 1:7) {
    # Each row is a genuine permutation
    expect_setequal(pm$perm[i, ], 1:12)
    # ... and `inv` really is its inverse
    expect_equal(pm$perm[i, ][pm$inv[i, ]], 1:12)
    expect_equal(pm$inv[i, ][pm$perm[i, ]], 1:12)
  }
})

test_that("make_perm_matrix is reproducible under a fixed seed", {
  set.seed(99)
  a <- make_perm_matrix(20, 5)
  set.seed(99)
  b <- make_perm_matrix(20, 5)
  expect_identical(a, b)
})

# ==============================================================================
# compute_perm_tmaps
#
# These are the tests that matter most: the permuted t-statistics are obtained
# from a closed-form rearrangement of Freedman-Lane rather than by refitting,
# so they are checked against literal refits.
# ==============================================================================

test_that("compute_perm_tmaps equals naive refits, unweighted", {
  expect_matches_naive(n = 120, p = 4, k = 3, m = 1, weighted = FALSE)
})

test_that("compute_perm_tmaps equals naive refits, WEIGHTED", {
  # The weighted case is the one that catches getting the whitening and the
  # permutation in the wrong order: sqrt(w) belongs to an observation row, but
  # permutation moves residuals between rows, so the two do not commute.
  # Unweighted runs stay correct either way, so this test is the real guard.
  expect_matches_naive(n = 120, p = 4, k = 3, m = 1, weighted = TRUE)
})

test_that("compute_perm_tmaps equals naive refits for every column position", {
  # First column (the intercept), a middle one, and the last
  expect_matches_naive(n = 120, p = 4, k = 1, m = 1, weighted = TRUE)
  expect_matches_naive(n = 120, p = 4, k = 2, m = 1, weighted = TRUE)
  expect_matches_naive(n = 120, p = 4, k = 4, m = 1, weighted = TRUE)
})

test_that("compute_perm_tmaps equals naive refits with multiple imputation", {
  expect_matches_naive(n = 120, p = 4, k = 3, m = 3, weighted = FALSE)
  expect_matches_naive(n = 120, p = 4, k = 3, m = 3, weighted = TRUE)
})

test_that("compute_perm_tmaps handles an intercept-only model", {
  # p = 1 leaves the reduced model empty, so the residuals are the data itself
  expect_matches_naive(n = 80, p = 1, k = 1, m = 1, weighted = TRUE)
})

test_that("compute_perm_tmaps equals naive refits with small n and many terms", {
  expect_matches_naive(n = 30, p = 8, k = 5, m = 2, weighted = TRUE, V = 20L)
})

test_that("perm_block does not change the result", {
  template <- make_perm_template(n = 100, p = 4, m = 1, weighted = TRUE)

  set.seed(3)
  Y <- matrix(rnorm(100 * 25), 100, 25)
  pm <- make_perm_matrix(100, 17)
  prep <- fit_reduced_lm(template, k = 2, perm_inv = pm$inv)

  # Blocking only bounds the memory of one intermediate product: it must not
  # change the statistic.
  # NOTE: equal, not *identical*. Blocking splits one matrix product into
  # several, which changes the order the partial sums are accumulated in, and
  # floating-point addition is not associative. The difference is a last-ulp
  # one (~2e-16 relative) and whether it appears at all depends on the BLAS:
  # this passed on Accelerate (macOS) and failed on OpenBLAS (CI) when it was
  # written as `expect_identical`.
  ref <- compute_perm_tmaps(Y, prep, m = 1, perm_block = 250L)

  expect_equal(compute_perm_tmaps(Y, prep, m = 1, perm_block = 1L), ref)
  expect_equal(compute_perm_tmaps(Y, prep, m = 1, perm_block = 5L), ref)
  expect_equal(compute_perm_tmaps(Y, prep, m = 1, perm_block = 1000L), ref)
})

# ==============================================================================
# fit_reduced_lm
# ==============================================================================

test_that("fit_reduced_lm rejects an out-of-range column", {
  template <- make_perm_template(n = 50, p = 3)
  pm <- make_perm_matrix(50, 3)

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    fit_reduced_lm(template, k = 0, perm_inv = pm$inv)
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    fit_reduced_lm(template, k = 4, perm_inv = pm$inv)
  )
})

test_that("fit_reduced_lm drops exactly the tested column", {
  template <- make_perm_template(n = 50, p = 4)
  pm <- make_perm_matrix(50, 3)

  prep <- fit_reduced_lm(template, k = 2, perm_inv = pm$inv)

  expect_length(prep, 1L)
  expect_equal(ncol(prep[[1]]$Xr), 3L)
  expect_equal(prep[[1]]$Xr, template$X[[1]][, -2, drop = FALSE])

  # G and Gw are indexed by permutation
  expect_equal(dim(prep[[1]]$G), c(3L, 50L))
  expect_equal(dim(prep[[1]]$Gw), c(3L, 50L))

  # Qsw is an n x p basis
  expect_equal(dim(prep[[1]]$Qsw), c(50L, 4L))
})

test_that("fit_reduced_lm leaves the reduced model empty for p = 1", {
  template <- make_perm_template(n = 40, p = 1)
  pm <- make_perm_matrix(40, 3)

  prep <- fit_reduced_lm(template, k = 1, perm_inv = pm$inv)

  expect_equal(ncol(prep[[1]]$Xr), 0L)
  expect_null(prep[[1]]$Hr)
})

test_that("the permuted t-maps reproduce the unpermuted fit under the identity", {
  # Sanity anchor: feeding in the identity permutation must give exactly the
  # t-statistic of the real model fit.
  template <- make_perm_template(n = 90, p = 4, weighted = TRUE)

  set.seed(5)
  Y <- matrix(rnorm(90 * 10), 90, 10)

  identity_perm <- matrix(seq_len(90), nrow = 1L)
  prep <- fit_reduced_lm(template, k = 3, perm_inv = identity_perm)

  got <- compute_perm_tmaps(Y, prep, m = 1)

  # Reference: the ordinary weighted least squares t for column 3
  fit <- fit_chunk_lm(Y, template, pvalue_method = "t")
  expected <- fit$coef[3, ] / fit$se[3, ]

  expect_equal(as.numeric(got[1, ]), as.numeric(expected), tolerance = 1e-8)
})

# ==============================================================================
# make_perm_blocks (restricted / exchangeability-block permutation)
# ==============================================================================

# sizes: group1=3, group2=2, group3=2, group4=3, group5=1
test_that("make_perm_blocks returns valid permutations and inverses", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(1)
  for (ty in c("within_between", "within", "between", "free")) {
    pm <- make_perm_blocks(block_group, nperm = 5, type = ty)
    expect_equal(dim(pm$perm), c(5L, length(block_group)), info = ty)
    for (i in 1:5) {
      expect_setequal(pm$perm[i, ], seq_along(block_group))
      expect_equal(pm$perm[i, ][pm$inv[i, ]], seq_along(block_group), info = ty)
    }
  }
})

test_that("'within' keeps every observation inside its own group", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(2)
  pm <- make_perm_blocks(block_group, nperm = 20, type = "within")

  for (i in 1:20) {
    # The group of the donor observation must equal the group of the target
    expect_equal(block_group[pm$perm[i, ]], block_group)
  }
})

test_that("'between' swaps whole groups and keeps within-group order", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(3)
  pm <- make_perm_blocks(block_group, nperm = 20, type = "between")

  for (i in 1:20) {
    p <- pm$perm[i, ]
    # Each target group is filled from exactly one donor group...
    donors <- tapply(block_group[p], block_group, unique)
    expect_all_true(as.vector(lengths(donors) == 1L))
    # ... of the same size
    expect_equal(
      as.integer(table(block_group[p])),
      as.integer(table(block_group))
    )
    # ... and the order inside each group is preserved (indices ascending)
    for (g in unique(block_group)) {
      idx <- p[block_group == g]
      expect_equal(idx, sort(idx))
    }
  }
})

test_that("'between' never mixes groups of different sizes", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(4)
  pm <- make_perm_blocks(block_group, nperm = 50, type = "between")
  sizes <- table(block_group)

  for (i in 1:50) {
    p <- pm$perm[i, ]
    for (g in unique(block_group)) {
      donor <- unique(block_group[p[block_group == g]])
      expect_equal(sizes[[as.character(donor)]], sizes[[as.character(g)]])
    }
  }
})

test_that("a group with a unique size stays in place under 'between'", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(5)
  # group 5 is the only singleton, so it has no exchangeable partner
  pm <- make_perm_blocks(block_group, nperm = 20, type = "between")
  singleton <- which(block_group == 5L)

  for (i in 1:20) {
    expect_equal(pm$perm[i, singleton], singleton)
  }
})

test_that("'within_between' both reorders and swaps", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(6)
  pm <- make_perm_blocks(block_group, nperm = 200, type = "within_between")

  # Donor groups must still match on size
  for (i in 1:200) {
    expect_equal(
      as.integer(table(block_group[pm$perm[i, ]])),
      as.integer(table(block_group))
    )
  }

  # Over many draws the within-group order should sometimes change, which
  # "between" alone would never do
  reordered <- vapply(
    seq_len(200),
    function(i) {
      idx <- pm$perm[i, block_group == 1L]
      !identical(idx, sort(idx))
    },
    logical(1)
  )

  expect_true(any(reordered))
})

test_that("make_perm_blocks warns when no two groups share a size", {
  # Sizes 1, 2, 3: nothing can be exchanged as a whole block.
  # NOTE: match a short phrase. cli wraps long messages, so a regexp spanning
  # what looks like one sentence can fall across a line break and never match.
  g <- c(1L, 2L, 2L, 3L, 3L, 3L)
  expect_message(
    make_perm_blocks(g, nperm = 2, type = "between"),
    regexp = "No two groups"
  )
})

test_that("'free' ignores the grouping", {
  block_group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L)

  set.seed(7)
  pm <- make_perm_blocks(block_group, nperm = 50, type = "free")

  # With unrestricted permutation the group structure is generally destroyed
  broken <- vapply(
    seq_len(50),
    function(i) {
      !identical(block_group[pm$perm[i, ]], block_group)
    },
    logical(1)
  )

  expect_true(any(broken))
})

# ==============================================================================
# compute_perm_tmaps_fastlmm
#
# Checked against generalized least squares done the slow, explicit way: build
# V, invert it, and refit each permuted outcome.
# ==============================================================================

test_that("compute_perm_tmaps_fastlmm equals explicit GLS refits", {
  set.seed(21)
  id <- rep(seq_len(25), each = 3)
  n <- length(id)
  dat <- data.frame(
    id = paste0("s", id),
    age = rnorm(n),
    sex = rbinom(n, 1, .5)
  )
  dat$y <- rnorm(n)

  fml <- y ~ age + sex + (1 | id)
  tmpl <- precompile_fastlmm(fml, list(dat), verbose = FALSE)

  k <- 2L # age
  V <- 12L
  Y <- matrix(rnorm(n * V), n, V)
  pm <- make_perm_blocks(tmpl$group, nperm = 5, type = "within_between")

  lam <- 0.42
  reduced <- verywise:::drop_fastlmm_column(tmpl, k)

  # icc_resolution tiny, so no vertices are merged into shared-variance groups
  got <- verywise:::compute_perm_tmaps_fastlmm(
    Y,
    rep(lam, V),
    tmpl,
    reduced,
    k,
    pm$perm,
    icc_resolution = 1e-9
  )

  # ---- explicit reference ------------------------------------------------
  grp <- tmpl$group
  Vmat <- diag(n) + lam * outer(grp, grp, "==")
  Vinv <- solve(Vmat)
  X <- tmpl$fits[[1]]$X
  Xr <- X[, -k, drop = FALSE]
  Ainv <- solve(t(X) %*% Vinv %*% X)
  Arinv <- solve(t(Xr) %*% Vinv %*% Xr)

  F0 <- Xr %*% (Arinv %*% (t(Xr) %*% Vinv %*% Y))
  R0 <- Y - F0

  ref <- matrix(NA_real_, 5L, V)
  for (pp in 1:5) {
    Ystar <- F0 + R0[pm$perm[pp, ], , drop = FALSE]
    beta <- Ainv %*% (t(X) %*% Vinv %*% Ystar)
    r <- Ystar - X %*% beta
    Q <- colSums(r * (Vinv %*% r))
    ref[pp, ] <- beta[k, ] / sqrt(Ainv[k, k] * Q / tmpl$df)
  }

  expect_equal(got, ref, tolerance = 1e-8)
})

test_that("compute_perm_tmaps_fastlmm reproduces the real fit under the identity", {
  set.seed(22)
  id <- rep(seq_len(20), each = 3)
  n <- length(id)
  dat <- data.frame(id = paste0("s", id), age = rnorm(n))
  dat$y <- rnorm(n)

  tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = FALSE)
  k <- 2L
  Y <- matrix(rnorm(n * 6L), n, 6L)
  lam <- 0.3

  got <- verywise:::compute_perm_tmaps_fastlmm(
    Y,
    rep(lam, 6L),
    tmpl,
    verywise:::drop_fastlmm_column(tmpl, k),
    k,
    matrix(seq_len(n), nrow = 1L),
    icc_resolution = 1e-9
  )

  grp <- tmpl$group
  Vinv <- solve(diag(n) + lam * outer(grp, grp, "=="))
  X <- tmpl$fits[[1]]$X
  Ainv <- solve(t(X) %*% Vinv %*% X)
  beta <- Ainv %*% (t(X) %*% Vinv %*% Y)
  r <- Y - X %*% beta
  Q <- colSums(r * (Vinv %*% r))
  expected <- beta[k, ] / sqrt(Ainv[k, k] * Q / tmpl$df)

  expect_equal(as.numeric(got[1, ]), as.numeric(expected), tolerance = 1e-8)
})

test_that("grouping vertices by ICC resolution does not change much", {
  # Vertices whose variance ratios are close are solved together using the
  # group mean. Tightening the resolution must approach the per-vertex answer.
  set.seed(23)
  id <- rep(seq_len(20), each = 3)
  n <- length(id)
  dat <- data.frame(id = paste0("s", id), age = rnorm(n))
  dat$y <- rnorm(n)

  tmpl <- precompile_fastlmm(y ~ age + (1 | id), list(dat), verbose = FALSE)
  k <- 2L
  V <- 10L
  Y <- matrix(rnorm(n * V), n, V)
  pm <- make_perm_blocks(tmpl$group, nperm = 3, type = "within")
  red <- verywise:::drop_fastlmm_column(tmpl, k)

  # Variance ratios spread over a narrow range
  lambda <- seq(0.30, 0.34, length.out = V)

  exact <- verywise:::compute_perm_tmaps_fastlmm(
    Y,
    lambda,
    tmpl,
    red,
    k,
    pm$perm,
    icc_resolution = 1e-9
  )
  coarse <- verywise:::compute_perm_tmaps_fastlmm(
    Y,
    lambda,
    tmpl,
    red,
    k,
    pm$perm,
    icc_resolution = 0.01
  )

  # The t-statistics are barely sensitive to the exact variance ratio
  expect_lt(max(abs(exact - coarse)), 0.01)
})
