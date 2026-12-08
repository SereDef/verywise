# =============================================================================
# Federated pipeline internals: the per-site summary statistics computed
# locally, and reading the site payloads back in for aggregation.
#
# Internal:
#   compute_site_moments()
#   decompress_site_payloads()
# =============================================================================

# NOTE: the federated aggregator reports the same fit statistics as
# `run_vw_fastlmm()` (see `FASTLMM_FIT_STATS`). It is the same model -- one
# random intercept, solved by the same `search_lambda()` -- just grouped by
# study site rather than by participant.

# == LOCAL SITE ================================================================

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
compute_site_moments <- function(X, ss_chunk) {
  if (nrow(X) != nrow(ss_chunk)) {
    vw_error(
      "The design matrix and the brain data have different numbers of
              rows."
    )
  }

  # .vw_assert_no_na(Y_block, "Y_block")
  # sum of Y
  Ysum = colSums(ss_chunk) # dim: B (1tY)
  # sum of squared Y
  Ysum2 = colSums(ss_chunk * ss_chunk) # dim: B (YtY)

  list(
    XtY = crossprod(X, ss_chunk), # dim: p x B
    psumsY = rbind(Ysum, Ysum2)
  )
}


# == AGGREGATOR ================================================================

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
  sites_list <- lapply(stats::setNames(nm = site_names), function(site) {
    site_results <- file.path(
      input_dir,
      site,
      paste(site, hemi, measure, sep = '.')
    )

    # Extract archive
    utils::untar(
      tarfile = file.path(input_dir, paste0(site, ".tar.gz")),
      exdir = file.path(input_dir, site)
    )

    # Load static info
    sinfo <- readRDS(paste0(site_results, ".static.rds"))

    sinfo[['XtY']] <- bigstatsr::big_attach(paste0(site_results, ".XtY.rds"))
    sinfo[['psumsY']] <- bigstatsr::big_attach(paste0(
      site_results,
      ".psumsY.rds"
    ))

    sinfo
  })

  # Step 2: Transpose
  component_names <- names(sites_list[[1]])

  site_payloads <- lapply(
    stats::setNames(nm = component_names),
    function(component) {
      values <- lapply(sites_list, `[[`, component)
      if (
        component %in%
          c('n_obs', 'n_good_vx', 'date_created', 'verywise_version')
      ) {
        unlist(values) # Convert list of "scalars" -> named vector
      } else if (component %in% c('terms', 'fs_template')) {
        # They should all be identical
        first <- values[[1]]
        is_identical <- vapply(values[-1], identical, logical(1), y = first)
        if (!all(is_identical)) {
          vw_error("{.field {component}} must be the same at every site.")
        }
        first
      } else {
        values # Keep as list (e.g., for matrices like XtX)
      }
    }
  )

  # TODO: warn if verywise version is not the same?
  # if not warn, the matrices have all the same dimensions

  site_payloads
}
