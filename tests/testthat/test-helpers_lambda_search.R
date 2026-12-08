test_that("refinement increases the profile likelihood it maximises", {
  # What the refinement guarantees is that it finds a *higher* profile
  # likelihood than the grid alone: `take_better()` only ever accepts a strict
  # improvement, so this is monotone by construction.
  #
  # It does NOT guarantee that every round moves tau^2 closer to lme4's
  # estimate. Those usually coincide, but tau^2 = lambda * Q/df and lme4
  # parametrises the variance differently, so a lambda nearer *our* optimum can
  # sit marginally further from lme4's tau^2. Asserting the latter made this
  # test depend on the particular dataset.
  dat <- make_long(n_sub = 40, n_per = 3, seed = 11)

  X <- stats::model.matrix(~ age + sex, dat)
  p <- ncol(X)
  grp <- match(dat$id, unique(dat$id))
  K <- length(unique(grp))
  n_per_group <- tabulate(grp, K)
  G <- t(rowsum(X, grp))
  Y <- cbind(dat$y)

  prof <- Filter(
    Negate(is.null),
    lapply(check_lambda_grid(NULL), function(l) {
      verywise:::compute_lambda_profile(
        l,
        XtX = crossprod(X),
        G = G,
        n_per_group = n_per_group
      )
    })
  )

  ll <- vapply(
    0:3,
    function(r) {
      verywise:::search_lambda(
        XtY = crossprod(X, Y),
        S = rowsum(Y, grp),
        YtY = colSums(Y * Y),
        lambda_prof = prof,
        XtX = crossprod(X),
        G = G,
        n_per_group = n_per_group,
        REML = TRUE,
        df = nrow(X) - p,
        n_refine_rounds = r
      )$logLL[1]
    },
    numeric(1)
  )

  # Never worse than the grid, and strictly better by the time it has had a
  # couple of rounds to narrow the bracket
  expect_all_true(diff(ll) >= 0)
  expect_gt(ll[3], ll[1])
})

test_that("the lambda_search summary records the settings compactly", {
  smry <- verywise:::summarize_lambda_search(
    lambda_search_control(grid = c(0, 1, 2), n_refine_rounds = 0L)
  )

  expect_equal(smry$n_grid, 3)
  expect_equal(smry$grid_range, c(0, 2))
  expect_equal(smry$n_refine_rounds, 0L)
})


test_that("lambda_search_control defaults are the documented grid", {
  ctl <- lambda_search_control()

  expect_s3_class(ctl, "lambda_search_control")
  expect_named(ctl, c("grid", "n_refine", "n_refine_rounds"))

  # Zero plus 40 log-spaced values spanning 1e-6 to 1e2
  expect_length(ctl$grid, 41)
  expect_equal(min(ctl$grid), 0)
  expect_equal(max(ctl$grid), 100)

  expect_identical(ctl$n_refine, 8L)
  expect_identical(ctl$n_refine_rounds, 2L)

  # The default is written once, in the signature: `check_lambda_grid(NULL)`
  # must resolve to the very same thing rather than keeping its own copy
  expect_identical(check_lambda_grid(NULL), ctl$grid)
})

test_that("lambda_search_control sorts, de-duplicates and validates the grid", {
  expect_equal(lambda_search_control(grid = c(2, 0, 1, 2))$grid, c(0, 1, 2))

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    lambda_search_control(grid = c(0, -1))
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    lambda_search_control(grid = c(0, NA))
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    lambda_search_control(grid = numeric(0))
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    lambda_search_control(n_refine = -1)
  )
  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    lambda_search_control(n_refine_rounds = 2.5)
  )
})

test_that("print.lambda_search_control says whether it refines", {
  # `cli` writes to the message stream, not stdout
  expect_message(print(lambda_search_control()), "81")
  expect_message(
    print(lambda_search_control(n_refine_rounds = 0)),
    "No refinement"
  )
})

# tfce_control
