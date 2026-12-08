# =============================================================================
# Pooling across multiply imputed datasets with Rubin's rules, one vertex at a
# time or vectorised over a chunk of vertices.
#
# Internal:
#   pool_vertex()
#   pool_chunk()
#   pool_cov()
#   compute_barnard_rubin_df()
# =============================================================================

#' @title
#' Pool \code{lme4::lmer} model output across imputed datasets
#'
#' @description
#' This function combines estimates, standard errors and p-values across imputed
#' datasets, for a single model (i.g., one vertex).
#' The function was largely taken from \code{mice::pool()} and
#' \code{mice::summary.mipo()} code. It averages the estimates of the
#' complete data model, and computes relevant statistics, following Rubin's
#' rules (Rubin, 1987, p. 76).
#'
#' \strong{P-values estimation}
#' Default:
#' P-values are estimated using the *t-as-z* approach. This is known
#' to the anti-conservative for small sample sizes but provides a
#' computationally efficient solution. Type I error control is addressed
#' more rigorously at the cluster-forming stage.
#' Wald Chi-square test
#' Satterthwaite Approximation
#'
#' The residuals of the model are currently simply averaged across imputed
#' datasets, for lack of a better idea of how to combine them.
#'
#' @param out_stats Output of \code{\link{fit_lmm}}, i.e.: a list containing:
#'  \itemize{
#'    \item \code{"stats"}: a dataframe with estimates and SEs for each fixed
#'                          effect term)
#'    \item \code{"resid"}: a vector of residuals for the given model.
#'    \item \code{"warning"}: a character vector with warning messages (if any)
#'  }
#'  Note that if a model failed for that dataset \code{out_stats} has form
#'  \code{list("error"="Error message")}
#' @param m Integer indicating the number of (imputed) dataset
#' @param n_terms Integer indicating the number of fixed effect terms
#' @param pvalue_method String indicating which approximation methods should be
#'   used to compute p-values. Options: \code{"t-as-z"}, \code{"wald-chi2"},
#'   \code{"satterthwaite"} (see Details). Default: \code{"t-as-z"}.
#' @param min_pvalue Float, used to avoid pvalues == 0L for which log10 is Inf.
#'   Set this to 0L if no trimming should be applied.
#'   Default: \code{2^-149} ( == 1.401298e-45) the smallest positive subnormal
#'   float.
#' @param cov_eff An optional vector or fixed effect term indices for which to extract
#'   a covariance (used in simple slope analyses).
#' 
#' @note
#' Used inside \code{\link{run_vw_lmm}}.
#'
#' @return A list containing the pooled coefficients, SEs, t- and p- values.
#'
#' @importFrom stats pnorm var
#'
#' @author Serena Defina, 2024.
#'
#' 
#'
#' @references
#' Rubin, D.B. (1987). \emph{Multiple Imputation for Nonresponse in Surveys}.
#' New York: John Wiley and Sons.
#' Luke, S.G. (2017). *Evaluating significance in linear mixed-effects models in R.*
#' Behavior research methods, 49(4), 1494-1502.
#' @noRd
pool_vertex <- function(out_stats, m, n_terms,
                    pvalue_method = "t-as-z",
                    min_pvalue =  2^-149,
                    cov_eff = NULL
                    ) {
  
  fails <- Filter(Negate(is.null), lapply(out_stats, `[[`, "error"))
  num_failed <- length(fails)                                                                 
                                                                                               
  if (num_failed > 0) {                                                                        
    error_msg <- paste(unique(unlist(fails)), collapse = " || ")                              
    prefix <- if (m == 1) "Model failed" else paste(num_failed, "/", m, "imputations failed")  
    return(paste0(prefix, ". Errors: ", error_msg))
  }

  if (pvalue_method != "t-as-z") {
    # TODO: https://www.r-bloggers.com/2014/02/three-ways-to-get-parameter-specific-p-values-from-lmer/
    # Wald chi-square tests / Satterthwaite approximation
    cli::cli_warn("p-value method {.val {pvalue_method}} is not supported for
                   mixed models; {.val t-as-z} was used.")
  }

  # Pool estimates and standard errors (Rubin's rules). `pool_chunk()` is the
  # single implementation of this math in the package: here it is applied to a
  # one-column "chunk" (i.e. one vertex).
  pooled <- pool_chunk(
    qhat = lapply(out_stats, function(o) matrix(o$stats$qhat, nrow = n_terms)),
    se   = lapply(out_stats, function(o) matrix(o$stats$se,   nrow = n_terms)),
    m = m,
    df_com = Inf, # degrees of freedom are not defined for `lmer` models
    pvalue_method = "t-as-z",
    min_pvalue = min_pvalue)

  if (m == 1) {
    out_stats <- out_stats[[1]]
    # No pooling needed, just reformat output
    return(
      list(coef = pooled$coef[, 1],
           se = pooled$se[, 1], # t = pooled$t[, 1],
           p = pooled$p[, 1],
           resid = as.vector(out_stats$resid),
           mfit = out_stats$model_fit,
           cov = out_stats$cov,
           warning = paste(out_stats$warning, collapse = " || "))
    )
  }

  # Extract warnings (if any)
  warnings <- lapply(out_stats, `[[`, "warning")
  warning_count <- sum(lengths(warnings) > 0)

  if (warning_count > 0) {
    # Replace only floating point numbers with <NUM>
    normalized_warnings <- gsub("\\b\\d+\\.\\d+(e[+-]?\\d+)?\\b", "<NUM>",
                                unlist(warnings, use.names = FALSE))
    warning_msg <- paste(warning_count, " / ", m, " imputations gave Warning(s): ",
                         paste(unique(normalized_warnings), collapse = " || "))
  } else {
    warning_msg <- ""
  }

  # Pooled covariance
  if (!is.null(cov_eff)) {
    # One column per imputation
    qbar <- do.call(cbind, lapply(out_stats, function(o) o$stats$qhat))

    # 1. Within-imputation covariance (ubar_cov)
    cov_vals <- unlist(lapply(out_stats, `[[`, "cov"))
    ubar_cov <- mean(cov_vals, na.rm = TRUE)

    # 2. Between-imputation covariance (b_cov)
    b_cov <- stats::cov(qbar[cov_eff[1], ], qbar[cov_eff[2], ])

    # 3. Total pooled covariance (t_cov)
    pooled_cov <- ubar_cov + (1 + 1 / m) * b_cov
  } else {
    pooled_cov <- NULL
  }

  list(coef = pooled$coef[, 1],
       se = pooled$se[, 1],
       p = pooled$p[, 1],
       # Average residuals across imputed datasets
       resid = colMeans(do.call(rbind, lapply(out_stats, `[[`, 'resid')), na.rm=TRUE),
       # Average fit statistics across imputed datasets
       mfit = colMeans(do.call(rbind, lapply(out_stats, `[[`, 'model_fit')), na.rm=TRUE),
       cov = pooled_cov,
       warning = warning_msg
  )
}


#' @title Vectorized pooling of linear model estimates across imputed datasets
#'
#' @description
#' Applies Rubin's rules to estimates and standard errors for many outcomes
#' (i.e. vertices) at once. This is the matrix equivalent of [pool_vertex()], which
#' operates one vertex at a time.
#'
#' @param qhat A `list` of `m` matrices of point estimates
#'   (`n_terms` x `n_vertices`).
#' @param se A `list` of `m` matrices of standard errors, same dimensions as
#'   `qhat`.
#' @param m Integer, the number of (imputed) datasets.
#' @param df_com Residual degrees of freedom of the complete-data model. Used
#'   for the Barnard-Rubin degrees of freedom adjustment (see
#'   [compute_barnard_rubin_df()]). Default: `Inf`.
#' @param pvalue_method Either `"t"` (default) or `"t-as-z"`, see [fit_chunk_lm()].
#' @param min_pvalue Numeric lower bound for p-values. Default: `2^-149`.
#'
#' @returns A `list` with the pooled `coef`, `se`, `t` and `p` matrices (and the
#'   degrees of freedom `df` used for the p-values).
#'
#' @references
#' Rubin, D.B. (1987). *Multiple Imputation for Nonresponse in Surveys*.
#' New York: John Wiley and Sons.
#'
#' Barnard, J. and Rubin, D.B. (1999). Small sample degrees of freedom with
#' multiple imputation. *Biometrika*, 86, 948-955.
#'
#' @author Serena Defina, 2026.
#' @noRd
pool_chunk <- function(qhat,
                         se,
                         m = length(qhat),
                         df_com = Inf,
                         pvalue_method = "t",
                         min_pvalue = 2^-149) {

  if (m == 1L) {

    coef <- qhat[[1]]
    se_p <- se[[1]]
    df <- df_com

  } else {

    # Pooled coefficient
    coef <- Reduce(`+`, qhat) / m
    # Within-imputation variance (mean squared SE)
    ubar <- Reduce(`+`, lapply(se, function(s) s * s)) / m
    # Between-imputation variance
    b <- Reduce(`+`, lapply(qhat, function(q) (q - coef)^2)) / (m - 1)
    # Total variance
    tvar <- ubar + (1 + 1 / m) * b

    se_p <- sqrt(tvar)

    # Barnard-Rubin adjusted degrees of freedom
    df <- compute_barnard_rubin_df(lambda = (1 + 1 / m) * b / tvar, m = m, dfcom = df_com)
  }

  tval <- coef / se_p

  pval <- if (pvalue_method == "t-as-z") {
    2 * stats::pnorm(-abs(tval))
  } else {
    2 * stats::pt(-abs(tval), df = df)
  }

  # pt() / pnorm() drop the dim attribute when `df` is a matrix
  dim(pval) <- dim(tval)

  pval[pval < min_pvalue] <- min_pvalue

  list(coef = coef, se = se_p, t = tval, p = pval, df = df)
}


#' @title Pool the covariance between two terms across imputed datasets
#'
#' @param cov_w List of `m` within-imputation covariance vectors (one value
#'   per vertex).
#' @param qhat List of `m` coefficient matrices (`n_terms` x `n_vertices`).
#' @param cov_eff Integer vector of length two: the two term indices.
#' @param m Number of (imputed) datasets.
#'
#' @returns A 1 x `n_vertices` matrix.
#'
#' @keywords internal
#' @noRd
pool_cov <- function(cov_w, qhat, cov_eff, m = length(cov_w)) {

  if (m == 1) return(matrix(cov_w[[1]], nrow = 1L))

  # Within-imputation covariance
  ubar_cov <- Reduce(`+`, cov_w) / m
  # Between-imputation covariance
  e1 <- do.call(rbind, lapply(qhat, function(q) q[cov_eff[1], ]))
  e2 <- do.call(rbind, lapply(qhat, function(q) q[cov_eff[2], ]))
  e1 <- e1 - rep(colMeans(e1), each = m)
  e2 <- e2 - rep(colMeans(e2), each = m)
  b_cov <- colSums(e1 * e2) / (m - 1)

  matrix(ubar_cov + (1 + 1 / m) * b_cov, nrow = 1L)
}


#' @title
#' Pooled degrees of freedom calculation
#'
#' @description
#' Edited from `mice::compute_barnard_rubin_df`. This function computes the residual
#' degrees of freedom for hypothesis testing, as proposed by Barnard & Rubin (1999).
#' It is used by [pool_chunk()] (and through it by [pool_vertex()]).
#'
#' @param lambda : Proportion of total variance due to missingness
#' @param m : Number of imputed datasets
#' @param dfcom : Residual degrees of freedom, estimated using `stats::df.residual()`
#'
#' @return  Value for the residual degrees of freedom
#'
#' @references
#' Barnard, J. and Rubin, D.B. (1999). Small sample degrees of
#' freedom with multiple imputation. \emph{Biometrika}, 86, 948-955.
#'
compute_barnard_rubin_df <- function(lambda, m, dfcom = Inf) {
  lambda[lambda < 1e-04] <- 1e-04
  dfold <- (m - 1) / lambda^2
  if (is.infinite(dfcom)) {
    df <- dfold
  } else {
    dfobs <- (dfcom + 1) / (dfcom + 3) * dfcom * (1 - lambda)
    df <- dfold * dfobs / (dfold + dfobs)
  }
  df
}
