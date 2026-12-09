# =============================================================================
# Model precompilation: everything that does not depend on the brain data
# (design matrix, weights, projections, checks) is computed once per analysis
# instead of once per vertex. One precompiler per model: lm (brain as outcome
# or predictor), lmm and fastlmm.
#
# Internal:
#   precompile_lm()
#   make_robust_spec()
#   precompile_lm_outcome()
#   build_model_frames()
#   check_design_consistency()
#   check_residual_df()
#   check_full_rank()
#   precompile_lm_predictor()
#   precompile_lmm()
#   precompile_fastlmm()
# =============================================================================

#' @title Pre-compute the design matrices (and projections) for a vertex-wise
#'  linear model
#'
#' @description
#' For a single-level linear model, the design matrix \eqn{X} is identical at
#' every vertex: only the outcome changes. This means that the most expensive
#' parts of the ordinary least squares (OLS) solution can be computed **once**,
#' before the vertex-wise loop:
#'
#' \deqn{(X'WX)^{-1} \quad \text{and} \quad H = (X'WX)^{-1}X'W}
#'
#' Coefficients for any outcome are then obtained with a single matrix
#' multiplication \eqn{\hat{\beta} = HY}, where \eqn{Y} can hold *many*
#' vertices at once (one column per vertex). This is the key trick behind the
#' speed of [run_vw_lm()] (inherited from the `QDECR` package) and it makes the
#' linear model about two orders of magnitude faster than the
#' one-model-per-vertex strategy used in [run_vw_lmm()].
#'
#' @param formula A two-sided `formula` object. When the brain measure is the
#'   outcome, only the right-hand side is used here (the left-hand side, i.e.
#'   the brain measure, is supplied at each vertex). When a `vw_` brain measure
#'   is on the right-hand side instead (brain as exposure, e.g.
#'   `bmi ~ vw_thickness + age`), a `vw_lm_predictor` template is returned: see
#'   `precompile_lm_predictor()`. Random-effect (`lme4`-style) terms are not allowed.
#' @param data_list A `list` of `data.frame` objects, typically constructed by
#'   [imp2list()]. Each element must contain all variables referenced by
#'   `formula`.
#' @param weights Either `NULL` (ordinary least squares), a numeric vector of
#'   observation weights with one element per row of each dataset, or a
#'   character string naming a column in each dataset that holds the weights.
#'   Weights must be strictly positive.
#' @param brain_role Where the brain measure is in `formula`, see
#'   `get_brain_role()`: it decides which template is built.
#' @param verbose Logical. If `TRUE`, emits a `cli` progress step.
#'
#' @returns With the brain as outcome, an object of class
#'   `c("vw_lm_outcome", "vw_lm_template")`: a `list` with elements
#' \describe{
#'   \item{`X`}{List of `m` design matrices (`n_obs` x `n_terms`).}
#'   \item{`H`}{List of `m` projection matrices \eqn{(X'WX)^{-1}X'W}
#'     (`n_terms` x `n_obs`).}
#'   \item{`XtX_inv`}{List of `m` unscaled covariance matrices
#'     \eqn{(X'WX)^{-1}}.}
#'   \item{`dXtX`}{List of `m` numeric vectors: `diag(XtX_inv)`, used for
#'     standard errors.}
#'   \item{`w`}{List of `m` weight vectors (or `NULL` entries if unweighted).}
#'   \item{`sw`}{List of `m` weight sums, and `sum(log(w))` (for the AIC).}
#'   \item{`keep`}{Integer vector of the rows (observations) used in the model,
#'     i.e. those with complete data on all model variables.}
#'   \item{`n_obs`}{Number of observations actually used (`length(keep)`).}
#'   \item{`n_terms`, `df`}{Number of fixed-effect terms and residual degrees
#'     of freedom (`n_obs - n_terms`).}
#'   \item{`terms`}{Character vector of fixed-effect term names.}
#'   \item{`has_intercept`}{Logical, whether the model includes an intercept
#'     (determines how \eqn{R^2} is computed).}
#'   \item{`m`}{Number of (imputed) datasets.}
#' }
#'
#' @seealso `fit_chunk_lm()`, which consumes this object, and [run_vw_lm()] for the
#'  main interface.
#'
#' @author Serena Defina, 2026.
#' @noRd
precompile_lm <- function(
  formula,
  data_list,
  weights = NULL,
  brain_role = get_brain_role(formula),
  se_type = "model",
  se_cluster = NULL,
  verbose = TRUE
) {
  if (verbose) {
    cli::cli_progress_step('Pre-compute design matrices', spinner = TRUE)
  }

  if (!is.null(reformulas::findbars(formula))) {
    vw_error(c(
      "x" = "`formula` contains random-effect terms.",
      ">" = "Use {.fn run_vw_lmm} for (multi-level) mixed models."
    ))
  }

  template <- if (brain_role$role == "exposure") {
    precompile_lm_predictor(
      formula,
      data_list = data_list,
      weights = weights,
      brain_var = brain_role$var
    )
  } else {
    precompile_lm_outcome(formula, data_list = data_list, weights = weights)
  }

  template$robust <- make_robust_spec(
    se_type,
    se_cluster = se_cluster,
    data1 = data_list[[1]],
    keep = template$keep,
    n_terms = template$n_terms
  )
  # Residual degrees of freedom of the t-tests: with cluster-robust standard
  # errors, the number of clusters minus one
  template$df_test <- template$robust$df %||% template$df

  if (verbose) {
    cli::cli_progress_done()
  }

  template
}


#' @title Settings for heteroskedasticity- or cluster-robust standard errors
#'
#' @description
#' Robust (sandwich) standard errors of a (weighted) least squares fit, with
#' the usual finite-sample corrections: HC1, \eqn{n / (n - p)}, or, with
#' clusters, CR1, \eqn{G / (G - 1) \cdot (n - 1) / (n - p)} (as
#' `sandwich::vcovHC(type = "HC1")` and `sandwich::vcovCL(type = "HC1")`).
#'
#' @param se_type `"model"` (model-based standard errors) or `"robust"`.
#' @param se_cluster `NULL`, or the name of the phenotype column that defines
#'   the clusters (e.g. the participant identifier).
#' @param data1 The first (imputed) dataset.
#' @param keep Rows used in the model.
#' @param n_terms Number of model terms.
#'
#' @returns `NULL` for model-based standard errors, otherwise a `list` with
#'   `cluster` (a contiguous integer index of the kept rows, or `NULL`),
#'   `n_clusters`, `adj` (the finite-sample factor) and `df` (the residual
#'   degrees of freedom of the t-tests: \eqn{G - 1} with clusters, `NULL`
#'   otherwise, i.e. the model's).
#'
#' @noRd
make_robust_spec <- function(se_type, se_cluster, data1, keep, n_terms) {
  if (identical(se_type, "model")) {
    return(NULL)
  }
  n <- length(keep)

  if (is.null(se_cluster)) {
    return(list(
      cluster = NULL,
      n_clusters = n,
      adj = n / (n - n_terms),
      df = NULL
    ))
  }

  ids <- data1[[se_cluster]][keep]
  if (anyNA(ids)) {
    vw_error(
      "The {.arg se_cluster} column {.val {se_cluster}} has missing values."
    )
  }
  cluster <- match(ids, unique(ids))
  n_clusters <- max(cluster)

  if (n_clusters < 2L) {
    vw_error("{.arg se_cluster} must define at least two clusters.")
  }

  list(
    cluster = cluster,
    n_clusters = n_clusters,
    adj = n_clusters / (n_clusters - 1) * (n - 1) / (n - n_terms),
    df = n_clusters - 1L
  )
}


#' @title Pre-compute a vertex-wise linear model with the brain as outcome
#'
#' @description
#' The design matrix is the same at every vertex, so its projection
#' \eqn{H = (X'WX)^{-1}X'W} is computed here, once: see `precompile_lm()`.
#'
#' @inheritParams precompile_lm
#'
#' @returns An object of class `c("vw_lm_outcome", "vw_lm_template")`, see
#'   `precompile_lm()`.
#'
#' @noRd
precompile_lm_outcome <- function(
  formula,
  data_list,
  weights = NULL,
  call = rlang::caller_env()
) {
  # Right-hand side only: the outcome is supplied vertex by vertex
  rhs_terms <- stats::delete.response(stats::terms(formula))

  m <- length(data_list)

  # 1. Model frames (observations with missing data are dropped) --------------
  frames <- build_model_frames(
    rhs_terms,
    data_list = data_list,
    weights = weights
  )

  keep <- frames$keep
  n_obs <- length(keep)
  w_list <- frames$w

  # 2. Design matrices and their projections ----------------------------------
  X <- lapply(frames$mf, function(mf) stats::model.matrix(rhs_terms, data = mf))

  term_names <- check_design_consistency(X)
  n_terms <- length(term_names)
  df <- check_residual_df(n_obs - n_terms, n_obs = n_obs, n_terms = n_terms)

  proj <- Map(
    function(Xi, wi) {
      check_full_rank(Xi, wi, term_names = term_names, call = call)
      compute_wls_proj(Xi, wi)
    },
    X,
    w_list
  )

  XtX_inv <- lapply(proj, `[[`, "XtX_inv")

  structure(
    list(
      X = X,
      H = lapply(proj, `[[`, "H"),
      XtX_inv = XtX_inv,
      dXtX = lapply(XtX_inv, diag),
      w = w_list,
      sw = lapply(w_list, function(w) if (is.null(w)) n_obs else sum(w)),
      slogw = lapply(w_list, function(w) if (is.null(w)) 0 else sum(log(w))),
      keep = keep,
      n_obs = n_obs,
      n_terms = n_terms,
      df = df,
      terms = term_names,
      has_intercept = attr(rhs_terms, "intercept") == 1L,
      m = m
    ),
    class = c("vw_lm_outcome", "vw_lm_template")
  )
}


#' @title Model frames shared by the linear model templates
#'
#' @description
#' Builds one model frame per (imputed) dataset, keeping only observations with
#' complete data on the model variables (and weights), and validates that the
#' missing data pattern is the same across imputations and that the weights
#' are strictly positive.
#'
#' @param tt A `terms` object.
#' @param data_list A `list` of `data.frame`s.
#' @param weights `NULL`, a numeric vector, or the name of a weights column.
#' @param group_var Optional name of a grouping variable (the random intercept
#'   of `precompile_fastlmm()`): observations missing it are dropped too.
#' @param call Caller to name in error messages.
#'
#' @returns A `list` with the complete-case model frames `mf` (one per
#'   dataset), the row indices `keep` used, the weights `w` (one vector, or
#'   `NULL`, per dataset) and, with `group_var`, the grouping `group` (one
#'   vector per dataset).
#'
#' @noRd
build_model_frames <- function(
  tt,
  data_list,
  weights = NULL,
  group_var = NULL,
  call = rlang::caller_env()
) {
  frames <- lapply(data_list, function(imp) {
    if (!is.null(group_var) && !group_var %in% names(imp)) {
      vw_error(
        "Grouping variable {.val {group_var}} is not in the phenotype
                data.",
        call = call
      )
    }

    mf <- stats::model.frame(tt, data = imp, na.action = stats::na.pass)

    w <- if (is.character(weights)) imp[[weights]] else weights

    complete <- stats::complete.cases(mf)
    if (!is.null(w)) {
      complete <- complete & !is.na(w)
    }
    if (!is.null(group_var)) {
      complete <- complete & !is.na(imp[[group_var]])
    }

    list(
      mf = mf[complete, , drop = FALSE],
      keep = which(complete),
      w = if (is.null(w)) NULL else as.numeric(w[complete]),
      group = if (!is.null(group_var)) imp[[group_var]][complete]
    )
  })

  keep <- frames[[1]]$keep

  if (!all(vapply(frames, function(f) identical(f$keep, keep), logical(1)))) {
    vw_error("Missing pattern is inconsistent across imputations.")
  }

  if (length(keep) == 0L) {
    vw_error("No complete observations left to fit the model.")
  }

  w_list <- lapply(frames, `[[`, "w")

  if (!is.null(w_list[[1]])) {
    bad_w <- vapply(w_list, function(w) any(!is.finite(w) | w <= 0), logical(1))
    if (any(bad_w)) {
      vw_error("`weights` must be strictly positive and finite.")
    }
  }

  list(
    mf = lapply(frames, `[[`, "mf"),
    keep = keep,
    w = w_list,
    group = lapply(frames, `[[`, "group")
  )
}


#' Checks shared by the precompilers
#'
#' * `check_design_consistency()`: the design matrices of all (imputed)
#'   datasets have the same columns. Returns their names.
#' * `check_residual_df()`: the model has residual degrees of freedom left.
#'   Returns `df`.
#' * `check_full_rank()`: the (weighted) design matrix has full column rank,
#'   so the least squares solution is unique.
#'
#' @noRd
check_design_consistency <- function(X_list, call = rlang::caller_env()) {
  term_names <- colnames(X_list[[1]])
  same <- vapply(X_list, \(x) identical(colnames(x), term_names), logical(1))
  if (!all(same)) {
    vw_error(
      c(
        "x" = "The design matrix is not the same across imputations.",
        "i" = "This usually means a factor has different levels in
                      different imputed datasets."
      ),
      call = call
    )
  }
  term_names
}

#' @rdname check_design_consistency
#' @noRd
check_residual_df <- function(df, n_obs, n_terms, call = rlang::caller_env()) {
  if (df <= 0L) {
    vw_error(
      c(
        "x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."
      ),
      call = call
    )
  }
  df
}

#' @rdname check_design_consistency
#' @noRd
check_full_rank <- function(
  X,
  w = NULL,
  term_names = colnames(X),
  call = rlang::caller_env()
) {
  rank <- qr(if (is.null(w)) X else X * sqrt(w))$rank
  if (rank < ncol(X)) {
    vw_error(
      c(
        "x" = "The design matrix is rank deficient
                      (rank {.val {rank}} < {.val {ncol(X)}} terms).",
        ">" = "Check for collinear or constant predictors in your model:
                      {.or {.val {term_names}}}."
      ),
      call = call
    )
  }
  invisible(rank)
}


#' @title Pre-compute a vertex-wise linear model with the brain as exposure
#'
#' @description
#' Template for models such as `bmi ~ vw_thickness * sex + age`, where the
#' outcome is a phenotype (the same at every vertex) and the brain measure
#' enters the design matrix. Only the brain-dependent columns change from
#' vertex to vertex, so the design is split into
#'
#' * \eqn{Z} (`n_obs` x `p`): the columns that do not involve the brain, the
#'   same at every vertex, and
#' * \eqn{B_v = x_v \circ D} (`n_obs` x `q`): the brain-dependent columns at
#'   vertex \eqn{v}, i.e. the brain data \eqn{x_v} times a fixed "modifier"
#'   matrix \eqn{D} (a column of ones for the main effect, the moderator for an
#'   interaction).
#'
#' By the Frisch-Waugh-Lovell theorem everything that involves \eqn{Z} alone
#' (its projection, the residualised outcome \eqn{\tilde{y}}) is computed here,
#' **once**; `fit_chunk_lm()` then only needs a `q` x `q` solve per vertex.
#'
#' \eqn{D} and \eqn{Z} are read straight from `model.matrix()`, evaluated with
#' the brain set to 0, 1 and 2. This handles any linear use of the brain measure
#' (main effects and interactions with numeric or factor moderators) and
#' rejects non-linear transformations (`log()`, `poly()`, `I(x^2)`, `scale()`,
#' ...), for which the design cannot be written as \eqn{x_v \circ D}.
#'
#' @inheritParams precompile_lm
#' @param brain_var Name of the brain measure variable (e.g. `"vw_thickness"`).
#'
#' @returns An object of class `c("vw_lm_predictor", "vw_lm_template")`.
#'
#' @author Serena Defina, 2026.
#'
#' @noRd
precompile_lm_predictor <- function(
  formula,
  data_list,
  weights = NULL,
  brain_var
) {
  tt <- stats::terms(formula)
  rhs_terms <- stats::delete.response(tt)

  m <- length(data_list)

  # Placeholder for the brain measure: only where it enters the design matters
  # here, its values are supplied vertex by vertex. NOTE: it is not constant,
  # so that transformations like `poly()` reach the linearity check below
  # (and fail there, with an informative message)
  data_list <- lapply(data_list, function(d) {
    d[[brain_var]] <- as.numeric(seq_len(nrow(d)))
    d
  })

  # 1. Model frames: the (phenotype) outcome is part of the complete cases ----
  frames <- build_model_frames(tt, data_list = data_list, weights = weights)

  keep <- frames$keep
  n_obs <- length(keep)
  w_list <- frames$w

  y_list <- lapply(frames$mf, function(mf) {
    y <- stats::model.response(mf)
    if (!is.numeric(y) || !is.null(dim(y))) {
      vw_error(c(
        "x" = "The outcome in `formula` must be a single numeric
                        variable.",
        "i" = "Got {.cls {class(y)}}."
      ))
    }
    as.numeric(y)
  })

  # 2. Design matrices with the brain fixed at 0, 1 and 2 ---------------------
  # NOTE: the model frame is built on the full data and subset afterwards (as
  # in `precompile_lm()`), so factor levels match `unpack_formula()`
  X_at <- function(d, value) {
    d[[brain_var]] <- rep(value, nrow(d))
    mf <- stats::model.frame(rhs_terms, data = d, na.action = stats::na.pass)
    stats::model.matrix(rhs_terms, data = mf[keep, , drop = FALSE])
  }

  not_linear <- function() {
    vw_error(
      c(
        "x" = "The brain measure {.val {brain_var}} must enter `formula`
                      linearly.",
        "i" = "Main effects and interactions (e.g.
                      {.code {brain_var} * sex}) are supported; transformations
                      such as {.code log()}, {.code poly()}, {.code I(x^2)} or
                      {.code scale()} are not.",
        ">" = "Transform the brain data before the analysis instead."
      ),
      call = NULL
    )
  }

  # A transformation can also fail outright on a constant placeholder (e.g.
  # `poly()` needs several unique values)
  X_list <- tryCatch(
    lapply(c(0, 1, 2), function(value) lapply(data_list, X_at, value = value)),
    error = function(e) not_linear()
  )

  X0 <- X_list[[1]]
  X1 <- X_list[[2]]
  X2 <- X_list[[3]]

  term_names <- check_design_consistency(X0)
  n_terms <- length(term_names)

  D_full <- Map(`-`, X1, X0)

  # The brain enters linearly only if the columns at brain = 2 are exactly
  # twice those at brain = 1 (relative to brain = 0)
  is_linear <- vapply(
    seq_len(m),
    function(i) {
      dev <- X2[[i]] - X0[[i]] - 2 * D_full[[i]]
      all(is.finite(dev)) && max(abs(dev)) <= 1e-8 * max(1, abs(D_full[[i]]))
    },
    logical(1)
  )

  if (!all(is_linear)) {
    not_linear()
  }

  is_brain <- Reduce(`|`, lapply(D_full, function(d) colSums(abs(d)) > 0))

  if (!any(is_brain)) {
    vw_error(
      "The brain measure {.val {brain_var}} does not enter the design
              matrix of `formula`."
    )
  }

  brain_cols <- which(is_brain)
  z_cols <- which(!is_brain)

  q <- length(brain_cols)
  p_z <- length(z_cols)

  df <- check_residual_df(n_obs - n_terms, n_obs = n_obs, n_terms = n_terms)

  Z <- lapply(X0, function(x) x[, z_cols, drop = FALSE])
  D <- lapply(D_full, function(d) d[, brain_cols, drop = FALSE])

  has_intercept <- attr(rhs_terms, "intercept") == 1L

  # 3. Covariate projections and the residualised outcome ----------------------
  H <- ZtZ_inv <- ytil <- gy <- vector("list", m)
  yWy <- tss <- numeric(m)

  for (i in seq_len(m)) {
    Zi <- Z[[i]]
    wi <- w_list[[i]]
    yi <- y_list[[i]]

    if (p_z > 0L) {
      check_full_rank(Zi, wi, term_names = term_names[z_cols])

      # H_Z = (Z'WZ)^-1 Z'W  (p_z x n_obs)
      proj <- compute_wls_proj(Zi, wi)
      ZtZ_inv[[i]] <- proj$XtX_inv
      Hi <- proj$H
    } else {
      # No covariates at all (e.g. `y ~ 0 + vw_thickness`)
      ZtZ_inv[[i]] <- matrix(0, 0L, 0L)
      Hi <- matrix(0, 0L, n_obs)
    }

    H[[i]] <- Hi

    gy[[i]] <- drop(Hi %*% yi)
    ytil[[i]] <- yi - drop(Zi %*% gy[[i]])

    wv <- if (is.null(wi)) 1 else wi
    yWy[i] <- sum(wv * ytil[[i]]^2)

    # Total sum of squares of the outcome (the same at every vertex)
    tss[i] <- if (has_intercept) {
      sw <- if (is.null(wi)) n_obs else sum(wi)
      sum(wv * yi^2) - sw * (sum(wv * yi) / sw)^2
    } else {
      sum(wv * yi^2)
    }
  }

  structure(
    list(
      Z = Z,
      H = H,
      ZtZ_inv = ZtZ_inv,
      dZ = lapply(ZtZ_inv, diag),
      D = D,
      ytil = ytil,
      gy = gy,
      yWy = yWy,
      tss = tss,
      w = w_list,
      sw = lapply(w_list, function(w) if (is.null(w)) n_obs else sum(w)),
      slogw = lapply(w_list, function(w) if (is.null(w)) 0 else sum(log(w))),
      keep = keep,
      n_obs = n_obs,
      n_terms = n_terms,
      q = q,
      df = df,
      terms = term_names,
      brain_var = brain_var,
      brain_cols = brain_cols,
      z_cols = z_cols,
      has_intercept = has_intercept,
      m = m
    ),
    class = c("vw_lm_predictor", "vw_lm_template")
  )
}


#' @title Pre-compile a linear mixed model template
#'
#' @description
#' Fits a `lme4::lmer` model (on each imputed dataset) using a dummy outcome
#' variable. It produces a list of fitted model templates that can be updated
#' with vertex outcome data, avoiding the overhead of re-specifying the
#' random-effects structure for every vertex/surface measure.
#'
#' @param formula A two-sided `formula` object passed to [lme4::lmer()].
#'   The left-hand side is replaced by a dummy outcome column named
#'   `vw_<measure>` before fitting.
#' @param data_list A `list` of `data.frame` objects, typically constructed
#'   by [imp2list()] Each element must contain all variables referenced by
#'   `formula`.
#' @param tmp_y A numeric vector used as the dummy outcome. Must have the
#'   same length as the number of rows in each element of `data_list`.
#' @param measure A character string naming the brain surface measure
#'   (e.g. `"thickness"`, `"area"`). Used to construct the temporary
#'   outcome column `vw_<measure>` injected into each imputed dataset.
#' @param weights Either `NULL` (no observation weights), a numeric vector
#'   of weights of the same length as the rows in each imputed dataset, or
#'   a character string giving the name of a column in each dataset that
#'   contains the weights.
#' @param REML Logical. Whether to use restricted maximum likelihood
#'   estimation. Passed directly to [lme4::lmer()]. Defaults to `TRUE`.
#' @param lmm_control A `lmerControl` object produced by
#'   [lme4::lmerControl()], used to fine-tune the optimiser behaviour.
#'   Defaults to `lme4::lmerControl(calc.derivs = FALSE)`.
#' @param verbose Logical. If `TRUE`, emits a `cli` progress step during
#'   model construction.
#'
#' @returns A `list` of the same length as `data_list`, where each element
#'   is a fitted `lmerMod` object estimated on the corresponding imputed
#'   dataset with the dummy outcome. Its `"lf"` attribute holds the matching
#'   [lme4::lFormula()] outputs, used by `make_lmm_refitter()`.
#'
#' @author Serena Defina, 2026
#'
#' @noRd
precompile_lmm <- function(
  formula,
  data_list,
  tmp_y,
  measure,
  weights = NULL,
  REML = TRUE,
  lmm_control = lme4::lmerControl(calc.derivs = FALSE),
  verbose
) {
  if (verbose) {
    cli::cli_progress_step('Construct model template', spinner = TRUE)
  }

  # Fit model template (once per imputed dataset)
  lf <- vector("list", length(data_list))

  model_template <- lapply(seq_along(data_list), function(i) {
    imp <- data_list[[i]]
    imp[paste0("vw_", measure)] <- tmp_y # dummy outcome

    weight_vec <- if (is.character(weights)) imp[[weights]] else weights

    args <- list(
      formula = formula,
      data = imp,
      REML = REML,
      control = lmm_control,
      weights = weight_vec
    )
    # The parsed model (frame, design and random-effect matrices) that
    # `make_lmm_refitter()` re-uses at every vertex
    lf[[i]] <<- suppressMessages(do.call(lme4::lFormula, args))

    suppressMessages(do.call(lme4::lmer, args))
  })
  names(model_template) <- names(data_list)
  attr(model_template, "lf") <- lf

  if (verbose) {
    cli::cli_progress_done()
  }
  model_template
}


#' @title Pre-compute the design and the lambda profile of a vertex-wise fast LMM
#'
#' @description
#' Everything that does not depend on the brain data: the design matrix, the
#' group sums, and, for each candidate variance ratio \eqn{\lambda}, the
#' Cholesky factor of \eqn{A(\lambda)} and the log-determinants needed by the
#' profile likelihood.
#'
#' @param formula A model formula with exactly one random intercept, see
#'   `unpack_fastlmm_formula()`.
#' @param data_list A `list` of `data.frame`s, see [imp2list()].
#' @param REML Logical. Optimize the restricted likelihood (`TRUE`, default) or
#'   the likelihood.
#' @param lambda_search Settings for the variance-ratio search: a
#'   [lambda_search_control()] object, a named `list` of its arguments, or `NULL`
#'   for the defaults.
#' @param ridge Numeric ridge penalty added to the diagonal of
#'   \eqn{A(\lambda)}, for numerical stability. Default: 0.
#' @param chol_tol Numeric. Smallest acceptable Cholesky pivot, see `compute_chol()`.
#' @param weights Optional participant weights: `NULL`, a numeric vector with
#'   one value per row, or the name of a column. They must be constant within
#'   each group, and need `REML = FALSE`.
#' @param verbose Logical.
#'
#' @details
#' With `weights` the model is fitted by weighted pseudo-likelihood, with the
#' weights at the participant level (Pfeffermann et al., 1998; Rabe-Hesketh &
#' Skrondal, 2006): each participant's log-likelihood contribution is
#' multiplied by its weight. `df` is then the weighted number of observations
#' \eqn{\sum_k w_k n_k} (the divisor of \eqn{\hat\sigma^2}), standard errors
#' are cluster-robust (see `finish_fastlmm()`) and `df_test` is
#' `n_groups - 1`.
#'
#' `ridge` and `chol_tol` are deliberately *not* part of `lambda_search`: they
#' govern the Cholesky factorization of \eqn{A(\lambda)} at a *given*
#' \eqn{\lambda}, which also happens on paths where nothing is being searched
#' for (the final refit at the chosen \eqn{\lambda}, and the permutation refits
#' behind `mtc = "tfce"`). They are properties of the design matrix's
#' conditioning, not of the search strategy.
#'
#' @returns An object of class `vw_fastlmm_template`: a `list` with one entry
#'   per imputed dataset (`fits`) plus the shared `terms`, `group`, `keep`,
#'   `n_obs`, `n_groups`, `n_terms`, `df`, `df_test`, `REML` and `m`. `df` is
#'   the divisor of the residual variance (`n_obs - n_terms` under REML,
#'   `n_obs` under ML) and enters the likelihood; `df_test` (`n_obs - n_terms`)
#'   is the residual degrees of freedom of the t-tests, whatever the estimator
#'   of the variance. With `weights`, also `w_obs` (the weight of every
#'   observation) and `group_w` (one per group); both are `NULL` otherwise.
#'
#' @seealso `fit_chunk_fastlmm()`, which consumes this, and [run_vw_fastlmm()].
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
precompile_fastlmm <- function(
  formula,
  data_list,
  REML = TRUE,
  lambda_search = NULL,
  ridge = 0,
  chol_tol = 1e-12,
  weights = NULL,
  verbose = TRUE
) {
  check_fastlmm_weights(weights, REML)

  if (verbose) {
    cli::cli_progress_step(
      'Pre-compute design and variance profile',
      spinner = TRUE
    )
  }

  parts <- unpack_fastlmm_formula(formula)
  group_var <- parts$group

  rhs_terms <- stats::delete.response(stats::terms(parts$formula))

  m <- length(data_list)

  lambda_search <- check_lambda_search(lambda_search)
  lambda_grid <- lambda_search$grid

  # 1. Model frames: drop observations missing any model variable --------------
  frames <- build_model_frames(
    rhs_terms,
    data_list = data_list,
    weights = weights,
    group_var = group_var
  )

  keep <- frames$keep
  n_obs <- length(keep)

  # The grouping is structural, so it must not differ between imputations
  group_raw <- frames$group[[1]]

  if (
    !all(vapply(
      frames$group,
      \(g) identical(as.character(g), as.character(group_raw)),
      logical(1)
    ))
  ) {
    vw_error(c(
      "x" = "The grouping variable {.val {group_var}} differs across
                      imputed datasets.",
      "i" = "Random-effect groupings should not be imputed."
    ))
  }

  # Recode to a contiguous 1..K integer index, which is what the group sums below
  # assume
  group_levels <- unique(as.character(group_raw))
  group <- match(as.character(group_raw), group_levels)
  n_groups <- length(group_levels)

  if (n_groups < 2L) {
    vw_error(c(
      "x" = "{.val {group_var}} has only {.val {n_groups}} level.",
      ">" = "A random intercept needs at least 2 groups; use
                      {.fn run_vw_lm} if there is no clustering."
    ))
  }

  if (n_groups == n_obs) {
    vw_message(
      c(
        "!" = "{.val {group_var}} has exactly one observation per group
                        ({.val {n_groups}}).",
        "i" = "The random intercept is then not separable from the
                        residual; consider {.fn run_vw_lm}."
      ),
      verbose = verbose
    )
  }

  n_per_group <- tabulate(group, nbins = n_groups)

  # Participant weights: one per group, the same in every imputation
  w_obs <- frames$w[[1]]
  group_w <- NULL
  if (!is.null(w_obs)) {
    same_w <- vapply(frames$w, \(w) isTRUE(all.equal(w, w_obs)), logical(1))
    if (!all(same_w)) {
      vw_error("{.arg weights} differ across imputed datasets.")
    }
    group_w <- as.vector(tapply(w_obs, group, max))
    if (any(abs(w_obs - group_w[group]) > 1e-8 * group_w[group])) {
      vw_error(c(
        "x" = "{.arg weights} are not constant within {.val {group_var}}.",
        "i" = "{.fn run_vw_fastlmm} takes participant-level weights (e.g. the
               inverse probability of taking part). For weights that differ
               between visits use {.fn run_vw_lm} with
               {.code se_type = \"robust\"} and {.arg se_cluster}."
      ))
    }
  }

  # 2. Per-imputation design, group sums and lambda profile -------------------
  X_list <- lapply(frames$mf, \(mf) stats::model.matrix(rhs_terms, data = mf))

  term_names <- check_design_consistency(X_list)
  n_terms <- length(term_names)

  df <- check_residual_df(
    if (REML) n_obs - n_terms else n_obs,
    n_obs = n_obs,
    n_terms = n_terms
  )
  # The ML divisor of sigma^2 is the weighted number of observations
  if (!is.null(w_obs)) {
    df <- sum(w_obs)
  }

  fits <- vector("list", m)

  for (i in seq_len(m)) {
    X <- X_list[[i]]

    check_full_rank(X, term_names = term_names)

    # Group sums of the design rows: G[, k] = X_k' 1_{n_k}  (p x K)
    G <- t(sum_rows_by_group(X, group, n_groups))

    # X'WX with weights. G stays unweighted: the participant weights enter
    # through the group shrinkage weights, see `compute_lambda_profile()`
    Xw <- if (is.null(w_obs)) X else X * w_obs
    XtX <- crossprod(Xw, X)

    # Profile over lambda: everything here is vertex-independent
    lambda_prof <- compute_lambda_profiles(
      lambda_grid,
      XtX = XtX,
      G = G,
      n_per_group = n_per_group,
      ridge = ridge,
      chol_tol = chol_tol,
      group_w = group_w
    )

    if (!length(lambda_prof)) {
      vw_error(c(
        "x" = "The design matrix is not positive-definite at any
               {.arg lambda_search} grid value.",
        ">" = "Check for collinear predictors, or pass a small
               {.arg ridge} (e.g. {.val {1e-6}})."
      ))
    }

    fits[[i]] <- list(
      X = X,
      Xw = Xw,
      G = G,
      XtX = XtX,
      lambda_prof = lambda_prof
    )
  }

  if (verbose) {
    cli::cli_progress_done()
  }

  structure(
    list(
      fits = fits,
      terms = term_names,
      group = group,
      group_levels = group_levels,
      n_per_group = n_per_group,
      keep = keep,
      n_obs = n_obs,
      n_groups = n_groups,
      n_terms = n_terms,
      df = df,
      # Cluster-robust tests (weights) have n_groups - 1 degrees of freedom
      df_test = if (is.null(w_obs)) n_obs - n_terms else n_groups - 1L,
      REML = REML,
      w_obs = w_obs,
      group_w = group_w,
      n_lambda = length(lambda_prof),
      lambda_search = lambda_search,
      n_refine = lambda_search$n_refine,
      n_refine_rounds = lambda_search$n_refine_rounds,
      ridge = ridge,
      chol_tol = chol_tol,
      m = m
    ),
    class = "vw_fastlmm_template"
  )
}
