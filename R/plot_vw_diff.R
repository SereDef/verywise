# =============================================================================
# Compare two vertex-wise maps: compute their difference (vw_diff()), plot it
# (plot_vw_diff()) and print summaries of it.
#
# Exported:
#   plot_vw_diff()
#   vw_diff()
# Internal:
#   compute_hemi_diff()
#   resolve_map()
#   print_diff_stats()
#   print_diff_cutoff()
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
#' @param lh_a,lh_b Left-hemisphere map: numeric vector or path to an MGH/GII
#'   file. Both must have the same length / vertex count. Pass `NULL` to
#'   omit the left hemisphere entirely.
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

  # helper: load from file path or return numeric vector as-is
  diff_map <- vw_diff(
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


#' Compute vertex-wise differences between two maps
#'
#' @description
#' Calculates the absolute difference (`a - b`) between two cortical surface maps
#' for both the left and right hemispheres. Prints statistical summaries of the
#' difference distribution.
#'
#' @param lh_a,lh_b Left hemisphere data maps (numeric vectors or file paths) to contrast.
#' @param rh_a,rh_b Right hemisphere data maps (numeric vectors or file paths) to contrast.
#' @param label_a Character string representing the name of the first map (`a`).
#' @param label_b Character string representing the name of the second map (`b`).
#' @param cutoffs Numeric vector of absolute-difference thresholds to report,
#'   in addition to the base `a < b` comparison at 0. For each nonzero cutoff
#'   `c`, prints the count/percentage of vertices where `a` exceeds `b` by more
#'   than `c`, and where `b` exceeds `a` by more than `c`. `0` is always
#'   included even if not explicitly passed. Default: `0`.
#' @param digits Integer, number of decimal places for the summary statistics
#'   row. Default: `3`.
#'
#' @return A named list containing `lh` and `rh` numeric vectors representing
#'   the calculated differences (`a - b`).
#' @export
#'
vw_diff <- function(
  lh_a = NULL,
  lh_b = NULL,
  rh_a = NULL,
  rh_b = NULL,
  label_a = "a",
  label_b = "b",
  cutoffs = 0,
  digits = 3
) {
  lh_diff <- compute_hemi_diff(resolve_map(lh_a), resolve_map(lh_b), "lh")
  rh_diff <- compute_hemi_diff(resolve_map(rh_a), resolve_map(rh_b), "rh")

  all_diff <- c(lh_diff, rh_diff)

  diff_summary <- print_diff_stats(
    all_diff,
    label_a = label_a,
    label_b = label_b,
    digits = digits
  )

  cutoffs <- sort(unique(c(0, cutoffs)))

  for (cutoff in cutoffs) {
    print_diff_cutoff(
      all_diff,
      cutoff = cutoff,
      label_a = label_a,
      label_b = label_b,
      n_finite = diff_summary$n_finite
    )
  }

  return(list('lh' = lh_diff, 'rh' = rh_diff))
}


#' Subtract hemisphere maps safely
#'
#' Internal helper to subtract map `b` from `a` with sanity and length checks.
#'
#' @keywords internal
#' @noRd
compute_hemi_diff <- function(a, b, hemi) {
  if (is.null(a) && is.null(b)) {
    return(NULL)
  }

  if (is.null(a) || is.null(b)) {
    which_null <- if (is.null(a)) "a" else "b"
    vw_error(c(
      "{hemi}_{which_null} is NULL",
      "i" = "You must supply both {hemi}_a and {hemi}_b, for a diff to be calculated."
    ))
  }

  if (length(a) != length(b)) {
    vw_error(c(
      "{hemi}_a and {hemi}_b have different lengths ({length(a)} vs {length(b)}).",
      "i" = "Both maps must be on the same surface template."
    ))
  }

  a - b
}


#' Resolve map input to numeric vector
#'
#' Internal helper to load an MGH file if a character path is provided,
#' or return the object directly if it's already a numeric vector.
#'
#' @keywords internal
#' @noRd
resolve_map <- function(x) {
  if (is.character(x)) {
    return(load_mgh(x))
  }
  if (is.null(x) || is.numeric(x)) {
    return(x)
  }
  vw_error(
    "{.arg {deparse(substitute(x))}} must be a numeric vector or a file path, not {.cls {class(x)}}."
  )
}


#' @title Print difference map summary statistics
#' @keywords internal
print_diff_stats <- function(all_diff, label_a, label_b, digits = 3, pad = 8) {
  qs <- stats::quantile(
    all_diff,
    probs = c(0, 0.25, 0.5, 0.75, 1),
    na.rm = TRUE
  )

  stat_vals <- round(
    c(
      Min = qs[[1]],
      Q1 = qs[[2]],
      Median = qs[[3]],
      Mean = mean(all_diff, na.rm = TRUE),
      Q3 = qs[[4]],
      Max = qs[[5]]
    ),
    digits
  )

  stat_length <- max(pad, max(nchar(stat_vals)) + 2L)

  n_finite <- sum(is.finite(all_diff))

  # Pad to a fixed width with non-breaking spaces (regular spaces get
  # collapsed/trimmed by cli's bullet rendering -- see print_median_range()
  # and the filler <- strrep('\u00a0', ...) convention of the .print_* helpers in helpers_summarize.R)
  filler <- function(x, pad = stat_length) {
    n_space <- pad - cli::ansi_nchar(x, type = 'width')
    strrep('\u00a0', max(n_space, 1))
  }

  header <- paste(
    vapply(names(stat_vals), function(nm) paste0(filler(nm), nm), character(1)),
    collapse = ''
  )

  values <- paste(
    vapply(
      names(stat_vals),
      function(nm) {
        plain <- cli::cli_format(cli_round(stat_vals[[nm]], digits))
        paste0(
          filler(plain),
          "{.val {cli_round(stat_vals[['",
          nm,
          "']], digits)}}"
        )
      },
      character(1)
    ),
    collapse = ''
  )

  vw_message(c(
    'i' = 'Difference map: {.strong {label_a}} - {.strong {label_b}} ({.val {n_finite}} vertices)',
    ' ' = '{header}',
    ' ' = values
  ))

  invisible(list(stats = stat_vals, n_finite = n_finite))
}


#' @title Print one cutoff line (or pair of lines) for a difference map
#' @keywords internal
print_diff_cutoff <- function(all_diff, cutoff, label_a, label_b, n_finite) {
  if (cutoff == 0) {
    n_neg <- sum(all_diff < 0, na.rm = TRUE)
    n_pos <- sum(all_diff > 0, na.rm = TRUE)
    p_neg <- round(100 * n_neg / n_finite, 1)
    p_pos <- round(100 * n_pos / n_finite, 1)

    vw_message(c(
      '*' = '{.strong {label_a} {"<"} {label_b}} in {.val {n_neg}} vertices ({.val {p_neg}}%)',
      '*' = '{.strong {label_a} {">"} {label_b}} in {.val {n_pos}} vertices ({.val {p_pos}}%)'
    ))
    return(invisible(NULL))
  }

  n_below <- sum(all_diff < -cutoff, na.rm = TRUE)
  n_above <- sum(all_diff > cutoff, na.rm = TRUE)

  p_below <- round(100 * n_below / n_finite, 1)
  p_above <- round(100 * n_above / n_finite, 1)

  vw_message(c(
    '*' = '{.strong {label_a} {"<<"} {label_b}} in {.val {n_below}} vertices ({.val {p_below}}%) [cut-off: {.val {-cutoff}}]',
    '*' = '{.strong {label_a} {">>"} {label_b}} in {.val {n_above}} vertices ({.val {p_above}}%) [cut-off: {.val {cutoff}}]'
  ))

  invisible(NULL)
}
