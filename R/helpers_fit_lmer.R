# =============================================================================
# Per-vertex lme4 fitting for the lmer-based pipelines: fit or refit one model,
# keep its output quiet, and extract its statistics.
#
# Internal:
#   fit_lmm()
#   refit_lmm()
#   make_lmm_refitter()
#   fit_quietly()
#   extract_lmm_stats()
#   calc_random_variance()
#   calc_safely()
#   describe_lmm_template()
# =============================================================================

#' @title Estimate a single outcome linear mixed model and extract statistics
#'
#' @description
#' Fits a linear mixed model to a single vertex outcome using [lme4::lmer()] and
#' extracts fixed effects and model fit statistics. This function
#' is called repeatedly across all cortical vertices during vertex-wise
#' analysis in the [run_vw_slowlmm()] pipeline.
#'
#' @param imp A data.frame containing the phenotype dataset
#'  (in verywise format).
#' @param y A numeric vector of outcome values representing a single
#'  vertex from the super-subject matrix.
#' @param y_name String with the outcome name (as specified in the formula)
#' @param model_formula A model formula object. This should specify a linear mixed
#'  model `lme4` syntax. Example: `vw_thickness ~ age * sex + site + (1|participant_id)`.
#' @param REML Logical specifying whether to optimize the REML criterion (as opposed to
#'  the log-likelihood). Default: TRUE. Use `REML = FALSE` if you intend to do model
#'  comparison (using AIC output).
#' @param lmm_control Optional list (of correct class, resulting from [lme4::lmerControl()]
#'  containing control parameters to be passed to [lme4::lmer()] (e.g. optimizer choice,
#'  convergence criteria, see the `?lmerControl` documentation for details.
#'  Default: (uses default settings).
#' @param weights Optional string or numeric vector of weights for the linear mixed model.
#'   You can use this argument to specify inverse-probability weights. If this
#'   is a string, the function look for a column with that name in the phenotype
#'   data. Note that these are not normalized or standardized in any way.
#'   Default: \code{NULL} (no weights).
#' @param cov_eff A vector or fixed effect term indices for which to extract a
#'   covariance (used in simple slope analyses).
#'
#' @returns The same named `list` as `refit_lmm()` (the two functions share
#'   their output formatting step, see `extract_lmm_stats()`):
#' **On error:** a single `error` element with the message produced by
#'   [lme4::lmer()].
#' **On success:** `stats` (a `data.frame` of `term`, `qhat` and `se`, one row
#'   per fixed-effect term), `resid`, `model_fit`, `cov` and `warning`.
#'
#' @seealso [run_vw_slowlmm()] for the main interface.
#'
#' @importFrom lme4 lmer fixef isSingular VarCorr
#' @importFrom stats vcov residuals AIC var predict
#' @noRd
fit_lmm <- function(
  imp,
  y,
  y_name,
  model_formula = NULL,
  REML,
  lmm_control,
  weights = NULL,
  cov_eff = NULL
) {
  if (!is.null(weights) && !is.numeric(weights)) {
    weights <- imp[[weights]]
  }

  fml_env <- environment(model_formula)
  environment(model_formula) <- list2env(
    list(weights = weights),
    parent = if (is.null(fml_env)) baseenv() else fml_env
  )

  # Fit linear mixed model using `lme4::lmer`
  fitted <- fit_quietly({
    # Add (vertex) outcome to (single) dataset
    imp[y_name] <- y

    lmer(
      formula = model_formula,
      data = imp,
      weights = weights,
      REML = REML,
      control = lmm_control
    )
  })

  if (!is.null(fitted$error)) {
    return(list("error" = fitted$error))
  }

  extract_lmm_stats(fitted$fit, cov_eff = cov_eff, warning_msg = fitted$warning)
}


#' @title Refit a pre-compiled linear mixed model with a new outcome and extract statistics
#'
#' @description
#' Refits a linear mixed model with data from a single vertex outcome and extracts fixed
#' effect and model fit statistics. Errors and warnings are caught and returned in the
#' output list rather than signalled to the caller, because the function is designed to be
#' used inside parallel loops (over vertices).
#'
#' @param refitter A refitting function for one (imputed) dataset, see
#'   `make_lmm_refitter()`.
#' @param y A numeric vector of outcome values representing a single vertex from the
#'   super-subject matrix.
#' @param cov_eff A vector or fixed effect term indices for which to extract a covariance
#'   (used in simple slope analyses).
#'
#' @returns A named `list` with one of two shapes:
#' **On error:**
#' \describe{
#'   \item{`error`}{`character(1)`. The error message produced by lme4.}
#' }
#' **On success:**
#' \describe{
#'   \item{`stats`}{A `data.frame` with columns `term` (character), `qhat` (numeric,
#'     fixed-effect estimate), and `se` (numeric, standard error), one row per
#'     fixed-effect term.}
#'   \item{`resid`}{Numeric vector of *marginal* residuals,
#'     \eqn{y - X\hat\beta}, used downstream for smoothness estimation.}
#'   \item{`df_resid`}{Residual degrees of freedom, `stats::df.residual()`.}
#'   \item{`model_fit`}{Named numeric vector containing, in order:
#'    `is_singular` (0/1), `aic`, `r2_condit`, `r2_margin`, and one `icc_<group>`
#'    per grouping factor.}
#'   \item{`warning`}{`character` vector of any warning or message strings captured
#'     during refitting. Zero-length if none occurred. Singular-fit boundary warnings
#'     are suppressed from this vector when singularity is already flagged in `model_fit`.}
#' }
#'
#' @details
#' Instead of fitting the model from scratch at each vertex, `verywise` builds
#' the model (formula parsing, design and random-effect matrices) once, and
#' only re-optimises it for each new outcome vector, starting from the variance
#' parameters of the template (see `make_lmm_refitter()`). The variance
#' components and fixed effects are fully re-estimated at every vertex: the
#' result is the same model as [lme4::lmer()] would fit.
#'
#' Variance components used for ICC and R\eqn{^2} are computed directly from
#' [lme4::VarCorr()] with no additional package dependencies:
#' \itemize{
#'   \item \strong{Var(random)} - for each random-effect term, its variance
#'     averaged over the observations,
#'     \eqn{\frac{1}{n}\sum_i z_i'\Sigma z_i} (Johnson, 2014). For a random
#'     intercept this is the intercept variance; with random slopes it depends
#'     on the values (and centring) of the slope covariates, and the ICC is an
#'     average over the observed covariate values rather than a single
#'     repeatability.
#'   \item \strong{Var(residual)} - residual variance
#'     \eqn{\hat{\sigma}^2}{sigma^2}.
#'   \item \strong{Var(fixed)} - variance of the marginal linear predictor
#'     \eqn{\mathrm{Var}(\mathbf{X}\hat{\beta})}{Var(X * beta)}.
#' }
#'
#' The three R\eqn{^2}/ICC quantities follow Nakagawa & Schielzeth (2013),
#' extended to random slopes by Johnson (2014):
#'
#' \deqn{
#'   \mathrm{ICC} = \frac{\sigma^2_{\mathrm{rand}}}{\sigma^2_{\mathrm{rand}} + \sigma^2_{\varepsilon}}
#' }{ICC = var_rand / (var_rand + var_resid)}
#'
#' \deqn{
#'   R^2_{\mathrm{marginal}} = \frac{\sigma^2_{\mathrm{fix}}}{\sigma^2_{\mathrm{fix}} + \sigma^2_{\mathrm{rand}} + \sigma^2_{\varepsilon}}
#' }{R2_marginal = var_fix / (var_fix + var_rand + var_resid)}
#'
#' \deqn{
#'   R^2_{\mathrm{conditional}} = \frac{\sigma^2_{\mathrm{fix}} + \sigma^2_{\mathrm{rand}}}{\sigma^2_{\mathrm{fix}} + \sigma^2_{\mathrm{rand}} + \sigma^2_{\varepsilon}}
#' }{R2_conditional = (var_fix + var_rand) / (var_fix + var_rand + var_resid)}
#'
#' Division-by-zero or other numeric edge cases in ICC and R\eqn{^2} are handled
#' by the internal helper `calc_safely()`.
#'
#' @references
#' Nakagawa, S., & Schielzeth, H. (2013). A general and simple method for
#' obtaining R² from generalized linear mixed-effects models.
#' *Methods in Ecology and Evolution*, 4(2), 133–142.
#' \doi{10.1111/j.2041-210x.2012.00261.x}
#'
#' Johnson, P.C.D. (2014). Extension of Nakagawa & Schielzeth's R2GLMM to
#' random slopes models. *Methods in Ecology and Evolution*, 5(9), 944-946.
#' \doi{10.1111/2041-210X.12225}
#'
#' @seealso `make_lmm_refitter()`, `precompile_lmm()` and [run_vw_lmm()] for the
#'   main interface.
#'
#' @importFrom lme4 fixef isSingular VarCorr
#' @importFrom stats vcov residuals AIC var predict
#' @noRd
refit_lmm <- function(refitter, y, cov_eff = NULL) {
  fitted <- fit_quietly(refitter(y))

  if (!is.null(fitted$error)) {
    return(list("error" = fitted$error))
  }

  extract_lmm_stats(fitted$fit, cov_eff = cov_eff, warning_msg = fitted$warning)
}


#' @title Build a fast refitting function from a linear mixed model template
#'
#' @description
#' Returns a function that fits the template model to a new outcome vector.
#' It does what [lme4::lmer()] does after the model has been set up (optimise
#' the deviance, check convergence, build the `merMod`), but re-uses one
#' deviance function across vertices, only swapping the response in place.
#' This avoids both the model construction of [lme4::lmer()] and the deep copy
#' of the model that [lme4::refit()] makes at every call.
#'
#' The deviance function is built lazily, once per R process: the returned
#' closure is serialized to the parallel workers, and the (pointer-based)
#' objects behind a deviance function are not meant to be serialized.
#'
#' @param model_template_i A fitted `lmerMod` template, see `precompile_lmm()`.
#' @param lf The output of [lme4::lFormula()] for the same model and data
#'   (stored by `precompile_lmm()` in its `"lf"` attribute).
#' @param lmm_control A [lme4::lmerControl()] object. All of its settings are
#'   honoured (the optimizer, its `optCtrl`, `calc.derivs`, `checkConv`, ...),
#'   as in [run_vw_slowlmm()].
#'
#' @returns A function of a numeric vector `y` (the vertex outcome, with one
#'   value per row of the phenotype data) returning a fitted `lmerMod`.
#'
#' @noRd
make_lmm_refitter <- function(model_template_i, lf, lmm_control) {
  theta0 <- lme4::getME(model_template_i, "theta")
  na_act <- attr(lf$fr, "na.action")
  n_fit <- nrow(lf$fr)
  mc <- model_template_i@call
  cache <- new.env(parent = emptyenv())

  function(y) {
    if (!identical(cache$pid, Sys.getpid())) {
      cache$devfun <- lme4::mkLmerDevfun(
        fr = lf$fr,
        X = lf$X,
        reTrms = lf$reTrms,
        REML = lf$REML,
        control = lmm_control
      )
      cache$pid <- Sys.getpid()
    }
    devfun <- cache$devfun
    rho <- environment(devfun)

    # Rows dropped by `na.action` when the template was built
    if (length(y) != n_fit && !is.null(na_act)) {
      y <- y[-na_act]
    }
    rho$resp$setResp(as.numeric(y))

    opt <- lme4::optimizeLmer(
      devfun,
      optimizer = lmm_control$optimizer,
      restart_edge = lmm_control$restart_edge,
      boundary.tol = lmm_control$boundary.tol,
      control = lmm_control$optCtrl,
      start = list(theta = theta0),
      calc.derivs = lmm_control$calc.derivs,
      use.last.params = lmm_control$use.last.params
    )
    conv <- lme4::checkConv(
      attr(opt, "derivs"),
      opt$par,
      ctrl = lmm_control$checkConv,
      lbound = rho$lower
    )
    lme4::mkMerMod(rho, opt, lf$reTrms, fr = lf$fr, mc = mc, lme4conv = conv)
  }
}


#' @title Fit a model, capturing errors, warnings and messages
#'
#' @description
#' Thin wrapper used by `refit_lmm()` and `fit_lmm()`, which are called
#' inside parallel loops (over vertices) where conditions must be *returned*
#' rather than signalled.
#'
#' @param expr An expression that fits a model. It is evaluated lazily, inside
#'   the error handler.
#'
#' @returns A `list` with elements `fit` (the fitted model, or `NULL` if it
#'   failed), `error` (`NULL` or the error message) and `warning` (a possibly
#'   zero-length character vector of warning / message strings).
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
fit_quietly <- function(expr) {
  error_msg <- NULL
  warning_msg <- character(0)

  fit <- withCallingHandlers(
    tryCatch(
      expr,
      error = function(e) {
        error_msg <<- conditionMessage(e)
        NULL
      }
    ),
    warning = function(w) {
      warning_msg <<- c(warning_msg, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      warning_msg <<- c(warning_msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )

  list(fit = fit, error = error_msg, warning = warning_msg)
}


#' @title Extract fixed effects and fit statistics from a fitted `lmerMod`
#'
#' @description
#' Shared "output formatting" step of `refit_lmm()` and `fit_lmm()`: it
#' extracts the fixed-effect estimates and their standard errors, the
#' (optional) covariance between two terms, the model residuals and the model
#' performance metrics described in `refit_lmm()`.
#'
#' @param fit A fitted [lme4::lmer()] model.
#' @param cov_eff Optional vector of two fixed-effect term indices for which to
#'   extract a covariance (used in simple slope analyses).
#' @param warning_msg Character vector of warnings captured while fitting (see
#'   `fit_quietly()`). Singular-fit boundary warnings are removed from it when
#'   singularity is already flagged in `model_fit`.
#'
#' @returns The success-shaped `list` documented in `refit_lmm()`.
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
extract_lmm_stats <- function(fit, cov_eff = NULL, warning_msg = character(0)) {
  coefs <- fixef(fit) # Fixed effects estimates
  vcov_mat <- as.matrix(vcov(fit))
  ses <- sqrt(diag(vcov_mat)) # Their standard errors

  fixed_stats <- data.frame(
    term = names(coefs),
    qhat = as.numeric(coefs),
    se = as.numeric(ses),
    row.names = NULL,
    check.names = FALSE
  )

  # Covariance ---------------------------------------------

  cov_int <- if (!is.null(cov_eff)) {
    unname(vcov_mat[cov_eff[1], cov_eff[2]])
  } else {
    NULL
  }

  # Model performance ------------------------------------

  is_singular <- as.numeric(isSingular(fit))

  # Add singularity to performance grid, but do not print the warning
  if (is_singular) {
    warning_msg <- warning_msg[
      !grepl("boundary (singular) fit", warning_msg, fixed = TRUE)
    ]
  }

  # Variance components. The variance of each random-effect term is averaged
  # over the observations, mean_i z_i' Sigma_g z_i (Johnson, 2014), which is
  # the intercept variance for a random intercept, and also accounts for
  # random slopes (whose contribution depends on the covariate values)
  vc <- VarCorr(fit)
  var_group <- calc_random_variance(vc, lme4::getME(fit, "mmList"))
  var_rand <- sum(var_group)
  var_rand_resid <- var_rand + attr(vc, "sc")^2
  var_fix <- var(predict(fit, re.form = NA)) # var(as.vector(X %*% beta))

  icc <- calc_safely(var_group / var_rand_resid)
  r2_margin <- calc_safely(var_fix / (var_fix + var_rand_resid))
  r2_condit <- calc_safely((var_fix + var_rand) / (var_fix + var_rand_resid))

  list(
    "stats" = fixed_stats,
    # Marginal residuals (y - X beta, i.e. random effects *not* removed) for
    # the smoothness estimate: for between-subject terms the noise that drives
    # the statistic includes the (smooth) subject-level deviations
    "resid" = as.vector(
      lme4::getME(fit, "y") - lme4::getME(fit, "X") %*% coefs
    ),
    # Residual degrees of freedom, for the p-values (as in `mice`)
    "df_resid" = stats::df.residual(fit),
    # Add model performance metrics
    "model_fit" = c(
      is_singular = is_singular,
      aic = AIC(fit),
      r2_condit = r2_condit,
      r2_margin = r2_margin,
      setNames(icc, paste0("icc_", names(icc)))
    ),
    "cov" = cov_int,
    "warning" = warning_msg
  )
}


#' @title Variance of each random-effect term, averaged over observations
#'
#' @param vc The [lme4::VarCorr()] of a fit.
#' @param mm The per-term random-effect model matrices,
#'   `lme4::getME(fit, "mmList")`, in the same order as `vc`.
#'
#' @returns A named numeric vector, one variance per term:
#'   \eqn{\mathrm{tr}(\Sigma_g Z_g'Z_g) / n = \frac{1}{n}\sum_i z_i'\Sigma_g z_i}
#'   (Johnson, 2014). For a random intercept this is its variance.
#'
#' @noRd
calc_random_variance <- function(vc, mm) {
  out <- vapply(
    seq_along(vc),
    function(g) {
      sigma_g <- as.matrix(vc[[g]])
      z_g <- as.matrix(mm[[g]])
      if (ncol(z_g) != ncol(sigma_g)) {
        return(sum(diag(sigma_g)))
      }
      sum(sigma_g * crossprod(z_g)) / nrow(z_g)
    },
    numeric(1)
  )
  stats::setNames(out, names(vc))
}


#' @title Safe calculation helper
#'
#' @description returns NA if any inputs are NULL/invalid
#'
#' @noRd
calc_safely <- function(expr) {
  result <- tryCatch(expr, error = function(e) NA_real_)
  if (is.null(result) || length(result) == 0) NA_real_ else result
}


#' Describe a precompiled lme4 model template
#'
#' @param model_template List of `lmerMod` fits, one per (imputed) dataset, see
#'   `precompile_lmm()`.
#'
#' @returns A `list` with `n_groups`, the named integer number of levels of
#'   each grouping factor, and `n_obs_effective`, the number of observations
#'   used by the fit. Errors when this differs between imputed datasets.
#'
#' @noRd
describe_lmm_template <- function(model_template) {
  n_groups <- lme4::ngrps(model_template[[1]])
  storage.mode(n_groups) <- "integer"

  n_obs_effective <- unique(vapply(model_template, stats::nobs, integer(1)))

  if (length(n_obs_effective) > 1L) {
    vw_error('Missing pattern is inconsistent across imputations.')
  }

  list(n_groups = n_groups, n_obs_effective = n_obs_effective)
}
