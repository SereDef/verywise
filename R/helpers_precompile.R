# =============================================================================
# Model precompilation: everything that does not depend on the brain data
# (design matrix, weights, projections, checks) is computed once per analysis
# instead of once per vertex. One precompiler per model: lm (brain as outcome
# or predictor), lmm and fastlmm.
#
# Internal:
#   precompile_lm()
#   build_model_frames()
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
#'   [fit_chunk_lm_predictor()]. Random-effect (`lme4`-style) terms are not allowed.
#' @param data_list A `list` of `data.frame` objects, typically constructed by
#'   [imp2list()]. Each element must contain all variables referenced by
#'   `formula`.
#' @param weights Either `NULL` (ordinary least squares), a numeric vector of
#'   observation weights with one element per row of each dataset, or a
#'   character string naming a column in each dataset that holds the weights.
#'   Weights must be strictly positive.
#' @param verbose Logical. If `TRUE`, emits a `cli` progress step.
#'
#' @returns An object of class `c("vw_lm_outcome", "vw_lm_template")`: a `list` with elements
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
#' @seealso [fit_chunk_lm()], which consumes this object, and [run_vw_lm()] for the
#'  main interface.
#'
#' @author Serena Defina, 2026.
#' @noRd
precompile_lm <- function(formula,
                          data_list,
                          weights = NULL,
                          verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Pre-compute design matrices', spinner = TRUE)

  if (any(grepl("\\|", deparse(formula, width.cutoff = 500L)))) {
    vw_error(c("x" = "`formula` contains random-effect terms.",
               ">" = "Use {.fn run_vw_lmm} for (multi-level) mixed models."))
  }

  # Brain as exposure: the design matrix changes from vertex to vertex, which
  # needs a different (Frisch-Waugh-Lovell) template
  brain <- get_brain_role(formula)

  if (brain$role == "exposure") {
    template <- precompile_lm_predictor(formula, data_list = data_list,
                                  weights = weights, brain_var = brain$var)
    if (verbose) cli::cli_progress_done()
    return(template)
  }

  # Right-hand side only: the outcome is supplied vertex by vertex
  rhs_terms <- stats::delete.response(stats::terms(formula))

  m <- length(data_list)

  # 1. Model frames (observations with missing data are dropped) --------------
  frames <- build_model_frames(rhs_terms, data_list = data_list, weights = weights)

  keep <- frames$keep
  n_obs <- length(keep)

  # 2. Design matrices and their projections ----------------------------------
  X <- lapply(frames$mf, function(mf) stats::model.matrix(rhs_terms, data = mf))

  term_names <- colnames(X[[1]])
  n_terms <- length(term_names)

  if (!all(vapply(X, function(x) identical(colnames(x), term_names), logical(1)))) {
    vw_error(c("x" = "The design matrix is not the same across imputations.",
               "i" = "This usually means a factor has different levels in
                      different imputed datasets."))
  }

  df <- n_obs - n_terms

  if (df <= 0L) {
    vw_error(c("x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."))
  }

  w_list <- frames$w

  XtX_inv <- vector("list", m)
  H <- vector("list", m)

  for (i in seq_len(m)) {

    Xi <- X[[i]]
    wi <- w_list[[i]]

    # Rank check: a rank-deficient X makes the OLS solution non-unique and
    # chol() below would fail with a cryptic error
    rank_i <- qr(if (is.null(wi)) Xi else Xi * sqrt(wi))$rank
    if (rank_i < n_terms) {
      vw_error(c("x" = "The design matrix is rank deficient
                        (rank {.val {rank_i}} < {.val {n_terms}} terms).",
                 ">" = "Check for collinear or constant predictors in your model:
                        {.or {.val {term_names}}}."))
    }

    XtWX <- if (is.null(wi)) crossprod(Xi) else crossprod(Xi * sqrt(wi))

    XtX_inv[[i]] <- chol2inv(chol(XtWX))

    # H = (X'WX)^-1 X'W  (n_terms x n_obs)
    Hi <- tcrossprod(XtX_inv[[i]], Xi)
    if (!is.null(wi)) Hi <- Hi * rep(wi, each = n_terms)

    H[[i]] <- Hi
  }

  if (verbose) cli::cli_progress_done()

  structure(
    list(X = X,
         H = H,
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
         m = m),
    class = c("vw_lm_outcome", "vw_lm_template"))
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
#'
#' @returns A `list` with the complete-case model frames `mf` (one per
#'   dataset), the row indices `keep` used, and the weights `w` (one vector,
#'   or `NULL`, per dataset).
#'
#' @keywords internal
#' @noRd
build_model_frames <- function(tt, data_list, weights = NULL) {

  frames <- lapply(data_list, function(imp) {

    mf <- stats::model.frame(tt, data = imp, na.action = stats::na.pass)

    w <- if (is.character(weights)) imp[[weights]] else weights

    complete <- stats::complete.cases(mf)
    if (!is.null(w)) complete <- complete & !is.na(w)

    list(mf = mf[complete, , drop = FALSE],
         keep = which(complete),
         w = if (is.null(w)) NULL else as.numeric(w[complete]))
  })

  keep <- frames[[1]]$keep

  if (!all(vapply(frames, function(f) identical(f$keep, keep), logical(1)))) {
    vw_error("Missing pattern is inconsistent across imputations.")
  }

  if (length(keep) == 0L) vw_error("No complete observations left to fit the model.")

  w_list <- lapply(frames, `[[`, "w")

  if (!is.null(w_list[[1]])) {
    bad_w <- vapply(w_list, function(w) any(!is.finite(w) | w <= 0), logical(1))
    if (any(bad_w)) {
      vw_error("`weights` must be strictly positive and finite.")
    }
  }

  list(mf = lapply(frames, `[[`, "mf"), keep = keep, w = w_list)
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
#' **once**; [fit_chunk_lm()] then only needs a `q` x `q` solve per vertex.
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
#' @keywords internal
#' @noRd
precompile_lm_predictor <- function(formula, data_list, weights = NULL, brain_var) {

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
      vw_error(c("x" = "The outcome in `formula` must be a single numeric
                        variable.",
                 "i" = "Got {.cls {class(y)}}."))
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
    vw_error(c("x" = "The brain measure {.val {brain_var}} must enter `formula`
                      linearly.",
               "i" = "Main effects and interactions (e.g.
                      {.code {brain_var} * sex}) are supported; transformations
                      such as {.code log()}, {.code poly()}, {.code I(x^2)} or
                      {.code scale()} are not.",
               ">" = "Transform the brain data before the analysis instead."),
             call = NULL)
  }

  # A transformation can also fail outright on a constant placeholder (e.g.
  # `poly()` needs several unique values)
  X_list <- tryCatch(
    lapply(c(0, 1, 2), function(value) lapply(data_list, X_at, value = value)),
    error = function(e) not_linear())

  X0 <- X_list[[1]]
  X1 <- X_list[[2]]
  X2 <- X_list[[3]]

  term_names <- colnames(X0[[1]])
  n_terms <- length(term_names)

  if (!all(vapply(X0, function(x) identical(colnames(x), term_names), logical(1)))) {
    vw_error(c("x" = "The design matrix is not the same across imputations.",
               "i" = "This usually means a factor has different levels in
                      different imputed datasets."))
  }

  D_full <- Map(`-`, X1, X0)

  # The brain enters linearly only if the columns at brain = 2 are exactly
  # twice those at brain = 1 (relative to brain = 0)
  is_linear <- vapply(seq_len(m), function(i) {
    dev <- X2[[i]] - X0[[i]] - 2 * D_full[[i]]
    all(is.finite(dev)) && max(abs(dev)) <= 1e-8 * max(1, abs(D_full[[i]]))
  }, logical(1))

  if (!all(is_linear)) not_linear()

  is_brain <- Reduce(`|`, lapply(D_full, function(d) colSums(abs(d)) > 0))

  if (!any(is_brain)) {
    vw_error("The brain measure {.val {brain_var}} does not enter the design
              matrix of `formula`.")
  }

  brain_cols <- which(is_brain)
  z_cols <- which(!is_brain)

  q <- length(brain_cols)
  p_z <- length(z_cols)

  df <- n_obs - n_terms

  if (df <= 0L) {
    vw_error(c("x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."))
  }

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

      Zw <- if (is.null(wi)) Zi else Zi * sqrt(wi)

      rank_i <- qr(Zw)$rank
      if (rank_i < p_z) {
        vw_error(c("x" = "The design matrix is rank deficient
                          (rank {.val {rank_i}} < {.val {p_z}} covariate terms).",
                   ">" = "Check for collinear or constant predictors in your
                          model: {.or {.val {term_names[z_cols]}}}."))
      }

      ZtZ_inv[[i]] <- chol2inv(chol(crossprod(Zw)))

      # H_Z = (Z'WZ)^-1 Z'W  (p_z x n_obs)
      Hi <- tcrossprod(ZtZ_inv[[i]], Zi)
      if (!is.null(wi)) Hi <- Hi * rep(wi, each = p_z)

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
    list(Z = Z,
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
         m = m),
    class = c("vw_lm_predictor", "vw_lm_template"))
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
#'   dataset with the dummy outcome. These objects are intended for use
#'   with [lme4::refit()] or equivalent downstream functions in the
#'   `verywise` pipeline.
#' 
#' @author Serena Defina, 2026
#' 
precompile_lmm <- function(formula,
                             data_list,
                             tmp_y,
                             measure,
                             weights = NULL,
                             REML = TRUE,
                             lmm_control = lme4::lmerControl(calc.derivs=FALSE),
                             verbose) {
  
  if (verbose) cli::cli_progress_step('Construct model template', spinner=TRUE)

  # Fit model template (once per imputed dataset)
  model_template <- lapply(data_list, function(imp) {

    imp[paste0("vw_", measure)] <- tmp_y  # dummy outcome
    
    weight_vec <- if (is.character(weights)) imp[[weights]] else weights
   
    tmp_fit <- suppressMessages(do.call(lme4::lmer, 
      list(formula = formula, data = imp, REML = REML, 
           control = lmm_control, weights = weight_vec)))

    # Embed the control settings into the call so update() can access them ?  
    # tmp_fit@call$control <- lmm_control
    # mp_fit@call$REML <- REML

    return(tmp_fit)
  })

  if (verbose) cli::cli_progress_done()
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
#'   [unpack_fastlmm_formula()].
#' @param data_list A `list` of `data.frame`s, see [imp2list()].
#' @param REML Logical. Optimize the restricted likelihood (`TRUE`, default) or
#'   the likelihood.
#' @param lambda_search Settings for the variance-ratio search: a
#'   [lambda_search_control()] object, a named `list` of its arguments, or `NULL`
#'   for the defaults.
#' @param ridge Numeric ridge penalty added to the diagonal of
#'   \eqn{A(\lambda)}, for numerical stability. Default: 0.
#' @param chol_tol Numeric. Smallest acceptable Cholesky pivot, see [compute_chol()].
#' @param verbose Logical.
#'
#' @details
#' `ridge` and `chol_tol` are deliberately *not* part of `lambda_search`: they
#' govern the Cholesky factorization of \eqn{A(\lambda)} at a *given*
#' \eqn{\lambda}, which also happens on paths where nothing is being searched
#' for (the final refit at the chosen \eqn{\lambda}, and the permutation refits
#' behind `mtc = "tfce"`). They are properties of the design matrix's
#' conditioning, not of the search strategy.
#'
#' @returns An object of class `vw_fastlmm_template`: a `list` with one entry
#'   per imputed dataset (`fits`) plus the shared `terms`, `group`, `keep`,
#'   `n_obs`, `n_groups`, `n_terms`, `df`, `REML` and `m`.
#'
#' @seealso [fit_chunk_fastlmm()], which consumes this, and [run_vw_fastlmm()].
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
precompile_fastlmm <- function(formula,
                               data_list,
                               REML = TRUE,
                               lambda_search = NULL,
                               ridge = 0,
                               chol_tol = 1e-12,
                               verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Pre-compute design and variance profile',
                                      spinner = TRUE)

  parts <- unpack_fastlmm_formula(formula)
  group_var <- parts$group

  rhs_terms <- stats::delete.response(stats::terms(parts$formula))

  m <- length(data_list)

  lambda_search <- check_lambda_search(lambda_search)
  lambda_grid <- lambda_search$grid

  # 1. Model frames: drop observations missing any model variable --------------
  frames <- lapply(data_list, function(imp) {

    if (!group_var %in% names(imp)) {
      vw_error("Grouping variable {.val {group_var}} is not in the phenotype data.")
    }

    mf <- stats::model.frame(rhs_terms, data = imp, na.action = stats::na.pass)

    complete <- stats::complete.cases(mf) & !is.na(imp[[group_var]])

    list(mf = mf[complete, , drop = FALSE],
         keep = which(complete),
         group = imp[[group_var]][complete])
  })

  keep <- frames[[1]]$keep

  if (!all(vapply(frames, function(f) identical(f$keep, keep), logical(1)))) {
    vw_error("Missing pattern is inconsistent across imputations.")
  }

  n_obs <- length(keep)

  if (n_obs == 0L) vw_error("No complete observations left to fit the model.")

  # The grouping is structural, so it must not differ between imputations
  group_raw <- frames[[1]]$group

  if (!all(vapply(frames, function(f) identical(as.character(f$group),
                                                as.character(group_raw)),
                  logical(1)))) {
    vw_error(c("x" = "The grouping variable {.val {group_var}} differs across
                      imputed datasets.",
               "i" = "Random-effect groupings should not be imputed."))
  }

  # Recode to a contiguous 1..K integer index, which is what the group sums below
  # assume
  group_levels <- unique(as.character(group_raw))
  group <- match(as.character(group_raw), group_levels)
  n_groups <- length(group_levels)

  if (n_groups < 2L) {
    vw_error(c("x" = "{.val {group_var}} has only {.val {n_groups}} level.",
               ">" = "A random intercept needs at least 2 groups; use
                      {.fn run_vw_lm} if there is no clustering."))
  }

  if (n_groups == n_obs) {
    vw_message(c("!" = "{.val {group_var}} has exactly one observation per group
                        ({.val {n_groups}}).",
                 "i" = "The random intercept is then not separable from the
                        residual; consider {.fn run_vw_lm}."),
               verbose = verbose)
  }

  n_per_group <- tabulate(group, nbins = n_groups)

  # 2. Per-imputation design, group sums and lambda profile -------------------
  X_list <- lapply(frames, function(f) stats::model.matrix(rhs_terms, data = f$mf))

  term_names <- colnames(X_list[[1]])
  n_terms <- length(term_names)

  if (!all(vapply(X_list, function(x) identical(colnames(x), term_names), logical(1)))) {
    vw_error(c("x" = "The design matrix is not the same across imputations.",
               "i" = "This usually means a factor has different levels in
                      different imputed datasets."))
  }

  df <- if (REML) n_obs - n_terms else n_obs

  if (df <= 0L) {
    vw_error(c("x" = "The model has no residual degrees of freedom
                      ({.val {n_obs}} observations, {.val {n_terms}} terms)."))
  }

  fits <- vector("list", m)

  for (i in seq_len(m)) {

    X <- X_list[[i]]

    rank_i <- qr(X)$rank
    if (rank_i < n_terms) {
      vw_error(c("x" = "The design matrix is rank deficient
                        (rank {.val {rank_i}} < {.val {n_terms}} terms).",
                 ">" = "Check for collinear or constant predictors:
                        {.or {.val {term_names}}}."))
    }

    # Group sums of the design rows: G[, k] = X_k' 1_{n_k}  (p x K)
    G <- t(sum_rows_by_group(X, group, n_groups))

    XtX <- crossprod(X)

    # Profile over lambda: everything here is vertex-independent
    lambda_prof <- Filter(Negate(is.null), lapply(lambda_grid, function(lambda) {
      compute_lambda_profile(lambda, XtX = XtX, G = G,
                              n_per_group = n_per_group,
                              ridge = ridge, chol_tol = chol_tol)
    }))

    if (!length(lambda_prof)) {
      vw_error(c(
        "x" = "The design matrix is not positive-definite at any
               {.arg lambda_search} grid value.",
        ">" = "Check for collinear predictors, or pass a small
               {.arg ridge} (e.g. {.val {1e-6}})."))
    }

    fits[[i]] <- list(X = X, G = G, XtX = XtX, lambda_prof = lambda_prof)
  }

  if (verbose) cli::cli_progress_done()

  structure(
    list(fits = fits,
         terms = term_names,
         group = group,
         group_levels = group_levels,
         n_per_group = n_per_group,
         keep = keep,
         n_obs = n_obs,
         n_groups = n_groups,
         n_terms = n_terms,
         df = df,
         REML = REML,
         n_lambda = length(lambda_prof),
         lambda_search = lambda_search,
         n_refine = lambda_search$n_refine,
         n_refine_rounds = lambda_search$n_refine_rounds,
         ridge = ridge,
         chol_tol = chol_tol,
         m = m),
    class = "vw_fastlmm_template")
}
