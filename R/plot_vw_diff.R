# =============================================================================
# Plot the difference between two vertex-wise maps; the difference itself is
# computed by vw_diff(), in compare_maps.R.
#
# Exported:
#   plot_vw_diff()
# =============================================================================

#' @title Plot the vertex-wise difference between two scalar maps
#'
#' @description
#' Computes the vertex-wise difference (`a - b`) between two surface maps
#' (numeric vectors or MGH/GII file paths) for each hemisphere, then renders
#' the result on a standard fsaverage surface via [plot_vw_surf()].
#'
#' Useful for contrasting two conditions, time-points, groups, or model terms
#' without pre-computing the difference outside R.
#'
#' @param a,b The two maps, each a `list(lh = , rh = )` of numeric vectors or
#'   `.mgh` file paths (e.g. one element of [get_maps()]), or a single vector
#'   or path. See [vw_diff()].
#' @param lh_a,lh_b Alternatively, the left-hemisphere maps: numeric vectors
#'   or paths to `.mgh` files. Both must have the same length / vertex count.
#'   Pass `NULL` to omit the left hemisphere entirely.
#' @param rh_a,rh_b Right-hemisphere map: same as above for the right
#'   hemisphere. Pass `NULL` to omit the right hemisphere.
#' @param label_a,label_b Short character labels used in the default figure
#'   title (e.g. `"group A"`, `"group B"`). Ignored when `title` is supplied via
#'   `...`.
#' @param cutoffs Numeric vector or cutoffs for counting positive and negative differences.
#'   Passed to [vw_diff()] for difference summary. Default = 0.
#' @param ... Additional arguments forwarded to [plot_vw_surf()],
#'   e.g. `surface`, `roi_outline`, `views`, `cmap`, `vmin`, `vmax`,
#'   `colorbar`, `colorbar_label`, `title`, `to_file`, `dpi`, `fs_home`,
#'   `fs_template`.
#'
#' @return Invisibly: the output of [plot_vw_surf()] - the temp HTML file path (interactive
#'   mode) or `to_file` path (static PNG mode).
#'   Called primarily for its side-effect of opening or saving the figure.
#'
#' @seealso [plot_vw_surf()], [plot_vw_map()] [vw_diff()]
#'
#'
#' @examplesIf rlang::is_installed("reticulate") && dir.exists("path/to/model1/")
#' # Two numeric vectors
#' plot_vw_diff(
#'   lh_a = lh_term1, lh_b = lh_term2,
#'   rh_a = rh_term1, rh_b = rh_term2,
#'   label_a = "Term 1", label_b = "Term 2",
#'   cmap = "RdBu_r"
#' )
#'
#' # Two models found with get_maps()
#' aic <- get_maps("path/to", "aic", model = c("model1", "model2"),
#'                 measure = "area")
#' plot_vw_diff(aic$model1, aic$model2, label_a = "model1", label_b = "model2")
#'
#' # Two MGH files, left hemisphere only
#' plot_vw_diff(
#'   lh_a = "path/to/model1/lh.area.aic.mgh",
#'   lh_b = "path/to/model2/lh.area.aic.mgh",
#'   label_a = "model1", label_b = "model2"
#' )
#'
#' @export
#'
plot_vw_diff <- function(
  a = NULL,
  b = NULL,
  lh_a = NULL,
  lh_b = NULL,
  rh_a = NULL,
  rh_b = NULL,
  label_a = "a",
  label_b = "b",
  cutoffs = 0,
  ...
) {
  require_packages('reticulate', call_fn = 'plot_vw_diff')

  diff_map <- vw_diff(
    a = a,
    b = b,
    lh_a = lh_a,
    lh_b = lh_b,
    rh_a = rh_a,
    rh_b = rh_b,
    label_a = label_a,
    label_b = label_b,
    cutoffs = cutoffs
  )

  dots <- list(...)

  dots$title <- dots$title %||%
    paste0("Difference: ", label_a, " \u2212 ", label_b)

  do.call(
    plot_vw_surf,
    c(
      list(lh = diff_map[['lh']], rh = diff_map[['rh']]),
      dots
    )
  )
}
