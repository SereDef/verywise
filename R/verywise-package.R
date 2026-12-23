# =============================================================================
# Package-level documentation.
# =============================================================================

#' verywise: vertex-wise statistical analysis of neuroimaging data
#'
#' Fits a statistical model at every vertex (or voxel) of the brain, for data
#' pre-processed with FreeSurfer. Longitudinal and multi-site designs are
#' supported through linear mixed models, meta-analysis and federated
#' analysis, as is multiply imputed phenotype data.
#'
#' @section Where to start:
#' * Analyses: [run_vw_lm()] (single-level linear models), [run_vw_lmm()]
#'   (linear mixed models), [run_vw_fastlmm()] (closed-form random-intercept
#'   models), [run_vw_meta()] and [run_vw_fed_local()] / [run_vw_fed_aggr()]
#'   (multi-site).
#' * Inspecting and plotting results: [summarize_results()],
#'   [extract_cluster_values()], [plot_vw_map()].
#' * Articles: `vignette("03-run-vw-lmm", package = "verywise")` and the
#'   website, <https://seredef.github.io/verywise/>.
#'
#' @keywords internal
#' @importFrom cli cli_progress_step cli_progress_done
"_PACKAGE"
