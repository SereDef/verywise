
# NOTE: the federated aggregator reports the same fit statistics as
# `run_vw_fastlmm()` (see `FASTLMM_FIT_STATS`). It is the same model -- one
# random intercept, solved by the same `.lambda_search()` -- just grouped by
# study site rather than by participant.

# ══ LOCAL SITE ════════════════════════════════════════════════════════════════

#' @title Compute the sum and sum of squares of Y
#' 
#' @description
#' Calculates the cross-product of the design matrix X with the vertex chunk Y (XtY),
#' along with the sum (1'Y) and sum of squares (Y'Y) for each vertex in the chunk.
#'
#' @param X Numeric matrix. The design matrix of dimension \eqn{n \times p}.
#' @param ss_chunk Numeric matrix. A chunk of the ss matrix of dimension \eqn{n \times B},
#'   where B is the block size (number of vertices in the chunk).
#'
#' @return A list containing:
#' \describe{
#'   \item{XtY}{A numeric matrix of dimension \eqn{p \times B}, representing \eqn{X^T Y}.}
#'   \item{psumsY}{A numeric matrix of dimension \eqn{2 \times B}. The first row contains
#'     the column sums of Y (\eqn{1^T Y}), and the second row contains the column sums
#'     of squared Y (\eqn{Y^T Y}).}
#' }
#' 
#' @author Serena Defina, 2026.
#' 
chunk_Ymats <- function(X, ss_chunk) {

  stopifnot(nrow(X) == nrow(ss_chunk))

  # .vw_assert_no_na(Y_block, "Y_block")
  # sum of Y
  Ysum = colSums(ss_chunk) # dim: B (1tY)
  # sum of squared Y
  Ysum2 = colSums(ss_chunk * ss_chunk) # dim: B (YtY)

  list(XtY = crossprod(X, ss_chunk), # dim: p x B
       psumsY = rbind(Ysum, Ysum2))
}

#' @title Compress a site's results into a tar.gz archive
#'
#' @description
#' Creates a gzip-compressed tar archive containing a sufficient statistics
#' from the local site. The archive is written to the output directory and 
#' can be safely shared among insititutions
#'
#' @param outp_dir Character scalar. Directory containing the local output files
#'   to be packaged (e.g., FBM `.rds` + `.bk` pairs and other `.rds` objects).
#' @param site_name Character scalar. Site identifier used as the archive basename
#'   (output file will be `{site_name}.tar.gz`).
#' @param then_rm_files Logical. Remove input files after compressing them? 
#'   Default: TRUE.
#'
#' @return Invisibly returns `NULL`. Called for its side effect of creating the
#'   `{site_name}.tar.gz` file.
#'
#' @examples
#' \dontrun{
#' # Suppose outp_dir contains:
#' #   XtY.rds, XtY.bk, psumsY.rds, psums.bk, static.rds
#' compress_local(outp_dir = "path/to/site_outputs", site_name = "siteA")
#' # Creates "siteA.tar.gz" in `outp_dir`.
#' }
#'
#' @author Serena Defina, 2026.
#' 
#' @export
#' 
compress_local <- function(outp_dir, site_name, then_rm_files = TRUE) {

  files_to_tar <- list.files(
    path = outp_dir,
    # Only this site's files (several sites may share an output directory)
    pattern = paste0("^", gsub("([.|()\\\\^{}+$*?\\[\\]])", "\\\\\\1", site_name),
                     "\\..*(XtY\\.rds|XtY\\.bk|psumsY\\.rds|psumsY\\.bk|static\\.rds)$"),
    full.names = FALSE)
  
  # Define the output tar path (absolute path so it's valid after setwd)
  tar_path <- file.path(normalizePath(outp_dir), paste0(site_name, ".tar.gz"))
  
  # Temporarily change working directory so files are stored without path prefixes
  old_wd <- setwd(outp_dir)
  on.exit(setwd(old_wd))
  
  # Create tar
  utils::tar(
    tarfile = tar_path,
    files = files_to_tar,
    compression = "gzip",
    tar = "internal" # cross-platform compatibility
  )

  if (then_rm_files) file.remove(files_to_tar)
    
  invisible(NULL)
}

# ══ AGGREGATOR ════════════════════════════════════════════════════════════════

#' @title Load and harmonise site payload archives
#'
#' @description
#' Extracts each site's \code{.tar.gz} archive, loads the static sufficient
#' statistics (\code{.static.rds}) and attaches the memory-mapped FBM objects
#' (\eqn{X^\top Y} and partial sums of \eqn{Y}), then transposes the resulting
#' list-of-sites into a list-of-components ready for the aggregation step.
#'
#' @details
#' Components that must be **identical** across sites (e.g. \code{terms},
#' \code{fs_template}) are validated and reduced to a single value; an error is
#' thrown if any site disagrees. Scalar components (e.g. \code{n_obs}) are
#' unlisted into named vectors. Matrix and FBM components are kept as lists of
#' length \eqn{K}.
#'
#' @param site_names Character vector of site identifiers.
#' @param input_dir Character. Directory containing \code{<site>.tar.gz} archives.
#' @param hemi Character. Hemisphere (\code{"lh"} or \code{"rh"}).
#' @param measure Character. Surface measure (derived from the model formula LHS).
#'
#' @return A named list with one element per payload component. Key elements:
#' \describe{
#'   \item{\code{n_obs}}{Named integer vector of per-site sample sizes.}
#'   \item{\code{terms}}{Character vector of fixed-effect term names (shared).}
#'   \item{\code{fs_template}}{FreeSurfer template name (shared).}
#'   \item{\code{XtX}}{List of \eqn{K} matrices \eqn{X_k^\top X_k} (\eqn{p \times p}).}
#'   \item{\code{X1}}{List of \eqn{K} vectors \eqn{X_k^\top \mathbf{1}_{n_k}} (length \eqn{p}).}
#'   \item{\code{XtY}}{List of \eqn{K} FBMs \eqn{X_k^\top Y_k} (\eqn{p \times V}).}
#'   \item{\code{psumsY}}{List of \eqn{K} FBMs with row 1 = \eqn{\mathbf{1}^\top Y_k}, row 2 = \eqn{Y_k^\top Y_k} (\eqn{2 \times V}).}
#' }
#'
#' @keywords internal
#' 
decompress_site_payloads <- function(site_names, input_dir, hemi, measure) {

  # Ensure path is correctly expanded if necessary
  input_dir <- normalizePath(input_dir)

  # Step 1: Extract and load each site information
  sites_list <- sapply(site_names, function(site) {

    site_results <- file.path(input_dir, site, paste(site, hemi, measure, sep = '.'))

    # Extract archive
    utils::untar(tarfile = file.path(input_dir, paste0(site, ".tar.gz")), 
                 exdir = file.path(input_dir, site))
    
    # Load static info
    sinfo <- readRDS(paste0(site_results, ".static.rds"))
    
    sinfo[['XtY']] <- bigstatsr::big_attach(paste0(site_results, ".XtY.rds"))
    sinfo[['psumsY']] <- bigstatsr::big_attach(paste0(site_results, ".psumsY.rds"))

    sinfo

  }, USE.NAMES = TRUE, simplify = FALSE)

  # Step 2: Transpose 
  component_names <- names(sites_list[[1]])

  site_payloads <- sapply(component_names, function(component) {
    values <- lapply(sites_list, `[[`, component)
    if (component %in% c('n_obs', 'n_good_vx', 'date_created', 'verywise_version')) {
      unlist(values)  # Convert list of "scalars" -> named vector
    } else if (component  %in% c('terms', 'fs_template')) {
      # They should all be identical
      first <- values[[1]]
      is_identical <- vapply(values[-1], identical, logical(1), y = first)
      if (!all(is_identical)) stop(paste(component, "must be consistent across sites"))
      first
    } else {
      values # Keep as list (e.g., for matrices like XtX)
    }
  }, USE.NAMES = TRUE, simplify = FALSE)
  
  # TODO: warn if verywise version is not the same?
  # if not warn, the matrices have all the same dimensions 
  
  site_payloads

}


#' @title Vertex-wise distributed LMM: per-chunk estimation
#'
#' @description
#' Core computational workhorse called by \code{\link{run_vw_fed_aggr}} for
#' each chunk of vertices. Given the pre-computed static lambda profile
#' \code{lambda_prof} and the chunk-specific sufficient statistics
#' (\eqn{X^\top Y}, \eqn{\mathbf{1}^\top Y}, \eqn{Y^\top Y}),
#' this function selects the optimal \eqn{\lambda} per vertex and returns
#' fixed-effect estimates, standard errors, p-values, and variance components.
#'
#' @details
#' For each candidate \eqn{\lambda} the dynamic quantities are:
#' \deqn{B(\lambda) = X^\top V^{-1} Y = \sum_k \bigl(X_k^\top Y_k - w_k \mathbf{x}_{k1} \mathbf{1}_k^\top Y_k \bigr)}
#' \deqn{C(\lambda) = Y^\top V^{-1} Y = \sum_k \bigl(Y_k^\top Y_k - w_k (\mathbf{1}_k^\top Y_k)^2 \bigr)}
#' where \eqn{w_k = \lambda / (1 + n_k \lambda)} is the site weight.
#' The profile (RE)ML log-likelihood is evaluated at each candidate
#' \eqn{\lambda} and the maximiser selected per vertex, then refined by
#' bracket narrowing so that the estimate is not limited to the grid
#' (see \code{.lambda_search()}).
#'
#' Standard errors are derived from \eqn{\text{Var}(\hat\beta) = \hat\sigma^2 A^{-1}},
#' with \eqn{A^{-1}} obtained via \code{\link[base]{chol2inv}} from the
#' pre-computed Cholesky factor.
#'
#' @param lambda_prof List. Output of the static lambda profile loop in
#'   \code{\link{run_vw_fed_aggr}}. Each element is a named list with fields
#'   \code{lambda}, \code{w} (site weights), \code{R} (Cholesky factor of
#'   \eqn{A}), \code{logdetA}, and \code{logdetV}.
#' @param X1 List of length \eqn{K}. Each element is the column vector of
#'   row-sums of the design matrix for site \eqn{k} (\eqn{X_k^\top \mathbf{1}_{n_k}}).
#' @param XtY List of length \eqn{K}. Each element is a \eqn{p \times C} matrix
#'   \eqn{X_k^\top Y_k} for the current chunk of \eqn{C} vertices.
#' @param sumY List of length \eqn{K}. Each element is a length-\eqn{C} vector
#'   \eqn{\mathbf{1}^\top Y_k} (column sums of the outcome chunk).
#' @param YtY List of length \eqn{K}. Each element is a length-\eqn{C} vector
#'   of element-wise squared column sums \eqn{Y_k^\top Y_k}.
#' @param n_terms Integer. Number of fixed-effect terms \eqn{p}.
#' @param chunk_size Integer. Number of vertices in the current chunk \eqn{C}.
#' @param n_sites Integer. Number of sites \eqn{K}.
#' @param REML Logical. Use REML (\code{TRUE}) or ML (\code{FALSE}) likelihood.
#' @param df Integer. Residual degrees of freedom (\eqn{N - p} for REML, \eqn{N} for ML).
#' @param XtX Numeric \eqn{p \times p} matrix: the pooled design cross-product
#'   \eqn{\sum_k X_k^\top X_k}. Required.
#' @param n_per_group Integer vector of per-site sample sizes. Required.
#' @param n_refine,n_refine_rounds Refinement settings for the variance ratio,
#'   see \code{\link{vw_lambda_search}}. Set \code{n_refine_rounds = 0} to
#'   select \eqn{\lambda} from the grid alone.
#' @param ridge,chol_tol Numerical stability settings, see
#'   \code{\link{precompile_fastlmm}}.
#'
#' @return A named list with four matrices, all with \eqn{C} columns:
#' \describe{
#'   \item{\code{coef}}{\eqn{p \times C} fixed-effect estimates.}
#'   \item{\code{se}}{\eqn{p \times C} standard errors.}
#'   \item{\code{pval}}{\eqn{p \times C} two-sided p-values.}
#'   \item{\code{mfit}}{Fit statistics, one row per entry of
#'     \code{FASTLMM_FIT_STATS}: the variance ratio \eqn{\hat\lambda}, the
#'     ICC, \eqn{\hat\sigma^2_\varepsilon}, \eqn{\hat\tau^2} and the AIC.}
#' }
#'
#' @keywords internal
#' 
chunk_dlmm <- function(lambda_prof, X1, XtY, sumY, YtY, n_terms, chunk_size,
                       n_sites, REML, df,
                       XtX = NULL, n_per_group = NULL,
                       n_refine = 8L, n_refine_rounds = 2L,
                       ridge = 0, chol_tol = 1e-12) {

  # Assemble the per-site statistics into the pooled form the solver uses:
  #   XtY_all = sum_k X_k'Y_k          (p x C)
  #   S       = rows of 1'Y_k          (K x C)
  #   YtY_all = sum_k Y_k'Y_k          (C)
  # The site weights then enter through G diag(w) S, see `.fastlmm_eval()`.
  XtY_all <- Reduce(`+`, XtY)
  S <- do.call(rbind, sumY)
  YtY_all <- Reduce(`+`, YtY)

  G <- do.call(cbind, X1)

  # `XtX` and `n_per_group` let the search build profiles at variance ratios
  # that are not on the grid. Without them it could only pick a grid point,
  # which leaves a discretisation error on the variance components.
  if (is.null(XtX) || is.null(n_per_group)) {
    vw_error(c(
      "x" = "{.fn chunk_dlmm} needs {.arg XtX} and {.arg n_per_group}.",
      "i" = "They are the pooled design cross-product and the per-site sample
             sizes, used to refine the variance ratio off the grid."))
  }

  best <- .lambda_search(XtY = XtY_all, S = S, YtY = YtY_all,
                         lambda_prof = lambda_prof,
                         XtX = XtX, G = G, n_per_group = n_per_group,
                         REML = REML, df = df,
                         n_refine = n_refine,
                         n_refine_rounds = n_refine_rounds,
                         ridge = ridge, chol_tol = chol_tol)

  # Storage
  coef <- matrix(NA_real_, nrow = n_terms, ncol = chunk_size)
  se <- matrix(NA_real_, nrow = n_terms, ncol = chunk_size)
  pval <- matrix(NA_real_, nrow = n_terms, ncol = chunk_size)
  mfit <- matrix(NA_real_, nrow = length(FASTLMM_FIT_STATS), ncol = chunk_size)

  # Finish the vertices that share a variance ratio together, so that each
  # Cholesky factor is formed once
  for (lam in sort(unique(stats::na.omit(best$lambda)))) {

    sel <- which(best$lambda == lam)

    lp <- .fastlmm_lambda_profile(lam, XtX = XtX, G = G,
                                  n_per_group = n_per_group,
                                  ridge = ridge, chol_tol = chol_tol)
    if (is.null(lp)) next

    # Var(beta) = sigma2 * A^-1
    sigma2 <- best$Q[sel] / df
    tau2 <- lam * sigma2

    beta <- best$beta[, sel, drop = FALSE]
    se_sel <- sqrt(outer(lp$Ainv_diag, sigma2))
    tval <- beta / se_sel

    coef[, sel] <- beta
    se[, sel] <- se_sel
    pval[, sel] <- 2 * stats::pt(abs(tval), df = df, lower.tail = FALSE)

    # Log-likelihood with the constants restored, for a reportable AIC. Same
    # expression as `chunk_fastlmm()` uses.
    log_lik <- -0.5 * (df * log(2 * pi) + df * log(sigma2) + lp$logdetV +
                         if (REML) lp$logdetA else 0) - 0.5 * df

    mfit[, sel] <- rbind(lam,
                         lam / (1 + lam),               # ICC
                         sigma2,
                         tau2,
                         -2 * log_lik + 2 * (n_terms + 2),   # AIC
                         deparse.level = 0)
  }

  list(coef = coef, se = se, pval = pval, mfit = mfit)
}


#' @title Robust Cholesky decomposition with positive-definiteness check
#'
#' @description
#' A safe wrapper around \code{\link[base]{chol}} that returns \code{NULL}
#' instead of throwing an error when the input matrix \code{A} is not
#' numerically positive-definite (PD). An additional near-singularity check
#' rejects decompositions whose smallest diagonal pivot falls below
#' \code{tol}, preventing numerically unstable downstream solves.
#'
#' @param A Numeric square matrix. Should be symmetric PD (e.g. a Hessian
#'   \eqn{X^\top V^{-1} X}).
#' @param tol Numeric. Minimum acceptable diagonal pivot. Default: \code{1e-12}.
#'
#' @return The upper-triangular Cholesky factor \eqn{R} such that
#'   \eqn{R^\top R = A}, or \code{NULL} if \code{A} is not sufficiently PD.
#'
#' @keywords internal
#' 
vw_chol <- function(A, tol = 1e-12) {

  R <- tryCatch(chol(A), error = function(e) NULL)
  
  # Failure: A is not PD ("Error: leading minor of order ... is not positive definite")
  if (is.null(R)) return(NULL) 
  
  # Extract the diagonal elements of the computed factor R
  d <- diag(R)

  # Check for:
  #  - empty matrices (edge case)
  #  - Inf or NaN values, which indicate numerical instability
  #  - Near-singularity. Even if chol() succeeds, very small diagonal entries imply the
  #    matrix is nearly singular (condition number is high). If the smallest pivot is 
  #    below tol (default 1e-12), treat the decomposition as failed to avoid numerical
  #    errors in downstream inverse calculations
  if (length(d) == 0L || any(!is.finite(d)) || min(d) < tol) return(NULL)
  
  # Happy path
  R
}

#' @title Solve a linear system given a Cholesky factor
#'
#' @description
#' Solves \eqn{A X = B} for \eqn{X} given the upper-triangular Cholesky factor
#' \eqn{R} of \eqn{A} (i.e. \eqn{R^\top R = A}), using forward and backward
#' substitution. This is numerically preferable to forming \eqn{A^{-1}} explicitly.
#'
#' @param R Upper-triangular matrix. Cholesky factor of \eqn{A} as returned by
#'   \code{\link{vw_chol}} or \code{\link[base]{chol}}.
#' @param B Numeric matrix (or vector). Right-hand side; must have the same
#'   number of rows as \code{R}.
#'
#' @return Numeric matrix \eqn{X = A^{-1} B} of the same dimensions as \code{B}.
#'
#' @keywords internal
#' 
vw_chol_solve <- function(R, B) {
  # Solve A X = B given chol(A)=R'R; base R: chol2inv(R) %*% B is ok for small p.
  # Use forwardsolve/backsolve for better numeric behavior.
  y <- forwardsolve(t(R), B, upper.tri = FALSE, transpose = FALSE)
  backsolve(R, y, upper.tri = TRUE, transpose = FALSE)
}

#' @title Profile (RE)ML log-likelihood for a single variance ratio
#'
#' @description
#' Computes the profile (RE)ML log-likelihood (up to constants) for a given
#' candidate \eqn{\lambda} and a vector of residual sum-of-squares values
#' \eqn{Q} across vertices. This is evaluated inside the \eqn{\lambda} grid
#' search to select the optimal variance ratio per vertex.
#'
#' @details
#' **REML** profile log-likelihood (constants dropped):
#' \deqn{\ell_{\text{REML}} = -\frac{1}{2} \left[ (N-p) \log\!\frac{Q}{N-p} + \log|V| + \log|A| \right]}
#'
#' **ML** profile log-likelihood (constants dropped):
#' \deqn{\ell_{\text{ML}} = -\frac{1}{2} \left[ N \log\!\frac{Q}{N} + \log|V| \right]}
#'
#' where \eqn{\log|V|} and \eqn{\log|A|} are the pre-computed log-determinants
#' passed as \code{logdetV} and \code{logdetA}.
#'
#' @param REML Logical. If \code{TRUE} (default), evaluate the REML objective;
#'   otherwise the ML objective.
#' @param df Integer. Degrees of freedom: \eqn{N - p} (REML) or \eqn{N} (ML).
#' @param Q Numeric vector of length \eqn{C} (chunk size). Residual sum of
#'   squares \eqn{Q = Y^\top V^{-1} Y - \hat\beta^\top X^\top V^{-1} Y} per vertex.
#'   Vertices with \code{Q <= 0} or non-finite values are pre-set to \code{NA}
#'   by the caller.
#' @param logdetV Numeric scalar. \eqn{\log |V(\lambda)|}, computed as
#'   \eqn{\sum_k \log(1 + n_k \lambda)}.
#' @param logdetA Numeric scalar. \eqn{\log |A(\lambda)|}, computed as
#'   \eqn{2 \sum_j \log R_{jj}} from the Cholesky factor.
#'
#' @return Numeric vector of length \eqn{C}; the profile log-likelihood value
#'   at this \eqn{\lambda} for each vertex in the chunk. Vertices with
#'   \code{NA} in \code{Q} propagate \code{NA}.
#'
#' @keywords internal
#' 
vw_logLL <- function(REML = TRUE, df, Q, logdetV, logdetA) {
    
    if (REML) {
      # REML: -0.5 * [ (N-p)*log(Q/(N-p)) + sum log(1+n_i*lam) + log|A| ]

      logLL <- -0.5 * (df * log(Q / df) + logdetV + logdetA)

    } else {
      # ML: -0.5 * [ N*log(Q/N) + sum log(1+n_i*lam) ]

      logLL <- -0.5 * (df * log(Q / df) + logdetV) 
    }
  
  logLL
}
