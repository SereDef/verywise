# =============================================================================
# Console summaries printed at the end of a pipeline: model fit, estimates and
# significant clusters.
#
# Internal:
#   compute_median_range()
#   read_cluster_summary()
#   compute_cluster_stats()
#   print_median_range()
#   print_cluster_stats()
#   summarize_lmm_fit()
#   summarize_lm_fit()
#   summarize_fastlmm_fit()
#   summarize_terms()
#   summarize_model_est()
#   summarize_model_clusters()
# =============================================================================

compute_median_range <- function(vec, digits) {
  q <- round(stats::quantile(vec, probs = c(0, 0.5, 1), na.rm = TRUE), digits)
  q <- stats::setNames(as.list(q), c('min', 'median', 'max'))
  q
}


#' Read an `mri_surfcluster` cluster summary table
#'
#' @description
#' Parses the `.cluster.summary` file written by `mri_surfcluster`, taking the
#' column names from the commented header line rather than assuming fixed
#' positions.
#'
#' This matters because the layout **differs between correction methods**: the
#' Monte Carlo summary has 13 columns
#' (`ClusterNo Max VtxMax Size(mm^2) MNIX MNIY MNIZ CWP CWPLow CWPHi NVtxs
#' WghtVtx Annot`) while the random field theory summary has 11, dropping
#' `CWPLow`/`CWPHi` (the simulation confidence interval, which has no analytic
#' equivalent) and naming the p-value column `GRFCWP`. Reading by name keeps
#' this robust to both, and to future FreeSurfer changes.
#'
#' @param file Path to the `.cluster.summary` file.
#'
#' @returns A `data.frame` with named columns, or `NULL` if the header could not
#'   be found.
#'
#' @keywords internal
#' @noRd
read_cluster_summary <- function(file) {
  lines <- readLines(file, warn = FALSE)

  # The last commented line before the data is the column header
  header_line <- grep("^#\\s*ClusterNo", lines, value = TRUE)

  tab <- utils::read.table(file)

  if (length(header_line) != 1L) {
    vw_message(c(
      "!" = "Could not find the column header in
                        {.file {basename(file)}}.",
      "i" = "Reporting the cluster summary without column names."
    ))
    return(tab)
  }

  nms <- strsplit(trimws(sub("^#\\s*", "", header_line)), "\\s+")[[1]]

  if (length(nms) != ncol(tab)) {
    vw_message(c(
      "!" = "{.file {basename(file)}} has {ncol(tab)} columns but
                        {length(nms)} header names.",
      "i" = "Reporting the cluster summary without column names."
    ))
    return(tab)
  }

  names(tab) <- nms
  tab
}


compute_cluster_stats <- function(
  ocn,
  coef,
  idx,
  result_path,
  stack_path = NULL,
  method = 'mcz',
  digits = 4
) {
  clust <- ocn[idx, ]
  betas <- coef[idx, ]

  n_clusters <- if (is.null(clust)) 0L else max(clust, na.rm = TRUE)

  out <- list(
    n_clusters = as.integer(n_clusters),
    coef_summary = compute_median_range(vec = betas, digits = digits)
  )

  if (n_clusters > 0) {
    # Each cluster-wise method writes its own summary, tagged with the infix in
    # `MTC_FILE_INFIX` (`cache` for mcz, `grf` for rft), so that several
    # methods can coexist in one output directory.
    infix <- MTC_FILE_INFIX[[method]]

    # Look next to the file `compute_clusters()` actually wrote. The stack path
    # is passed in rather than rebuilt here, because it is not always
    # `<result_path>.stack<idx>`: `run_vw_meta()` estimates a single term and
    # writes `<result_path>.*` with no stack infix at all.
    stack_path <- stack_path %||% paste0(result_path, ".stack", idx)

    # Stack names are full of dots, which are regex metacharacters here
    stack_rx <- gsub(".", "\\.", basename(stack_path), fixed = TRUE)

    fs_summary_file <- list.files(
      path = dirname(stack_path),
      pattern = paste0("^", stack_rx, '\\.', infix, '.*\\.cluster\\.summary$'),
      full.names = TRUE
    )

    if (length(fs_summary_file) != 1L) {
      vw_message(c(
        '!' = 'Expected exactly 1 {method} cluster summary for stack {idx}',
        'i' = '{length(fs_summary_file)} found: {fs_summary_file}',
        '>' = 'Skipping summary.'
      ))
    } else {
      fs_summary <- read_cluster_summary(fs_summary_file)

      # Coefficient distribution within each cluster. Vertices not in any
      # cluster are labelled 0; drop that group explicitly rather than by
      # position, since it is absent when every masked vertex is in a cluster.
      my_summary <- tapply(betas, clust, summary)
      my_summary <- my_summary[names(my_summary) != "0"]

      comb_summary <- cbind(
        fs_summary,
        as.data.frame(do.call(rbind, my_summary))
      )

      # The cluster-wise p-value column is named after the method that produced
      # it: `CWP` for the Monte Carlo simulations, `GRFCWP` for random field
      # theory. Everything else is shared, see `read_cluster_summary()`.
      p_col <- intersect(c("CWP", "GRFCWP"), names(comb_summary))[1]

      summary_map <- c(
        'cluster_id' = 'ClusterNo',
        'cluster_size' = 'NVtxs',
        'cluster_area' = 'Size(mm^2)',
        'cluster_p' = p_col,
        'peak_id' = 'VtxMax',
        'peak_ROI' = 'Annot',
        'min_coef' = 'Min.',
        'median_coef' = 'Median',
        'max_coef' = 'Max.'
      )

      missing_cols <- setdiff(summary_map, names(comb_summary))

      if (length(missing_cols)) {
        vw_message(c(
          '!' = 'Unexpected {method} cluster summary layout: missing
                            {.val {missing_cols}}.',
          '>' = 'Reporting the raw summary table instead.'
        ))
        out[['cluster_summary']] <- comb_summary
      } else {
        out[['cluster_summary']] <- stats::setNames(
          comb_summary[summary_map],
          names(summary_map)
        )
      }
    }
  }
  out
}


print_median_range <- function(
  mat,
  idx = NULL,
  name = '',
  digits = 4,
  pad = 15,
  note = '',
  verbose = TRUE
) {
  vec <- if (is.null(idx)) mat else mat[idx, ]

  q <- compute_median_range(vec = vec, digits = digits)

  n_space <- pad - cli::ansi_nchar(name, type = 'width')
  filler <- strrep('\u00a0', max(n_space, 1))

  vw_message(
    "* {.strong {name}}:{filler}{.val {cli_round(q[['median']], digits)}}
  [{.val {cli_round(q[['min']], digits)}}, {.val {cli_round(q[['max']], digits)}}]
  {.time {note}}",
    verbose = verbose
  )

  q
}


print_cluster_stats <- function(
  ocn_mat,
  coef_mat,
  idx,
  name = '',
  result_path = '.',
  stack_path = NULL,
  method = 'mcz',
  digits = 4,
  pad = 15,
  note = '',
  verbose = TRUE
) {
  clust_stats <- compute_cluster_stats(
    ocn = ocn_mat,
    coef = coef_mat,
    idx = idx,
    result_path = result_path,
    stack_path = stack_path,
    method = method,
    digits = digits
  )

  n_clusters <- clust_stats[['n_clusters']]
  q <- clust_stats[['coef_summary']]

  n_space <- pad - cli::ansi_nchar(name, type = 'width')
  filler <- strrep('\u00a0', max(n_space, 1))
  filler2 <- strrep('\u00a0', 3 - cli::ansi_nchar(n_clusters, type = 'width'))

  msg <- '* {.strong {name}}:{filler}{n_clusters} clusters{filler2}|'

  if (n_clusters > 0) {
    msg <- paste(
      msg,
      "{.val {cli_round(q[['median']], digits)}} [{.val {cli_round(q[['min']], digits)}}, {.val {cli_round(q[['max']], digits)}}] {.time {note}}"
    )
  }

  vw_message(msg, verbose = verbose)

  clust_stats
}


summarize_lmm_fit <- function(fitstats, random_terms, verbose = TRUE) {
  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way;
  # `print_median_range()` already returns its value whatever `verbose` is and
  # only gates the printing. Bailing out here left `model_fit: ~` in the yaml
  # of every run made with `verbose = FALSE`.

  # Row 1: singular fits -------------------------------------------------------------
  singular_fits <- table(fitstats[1, ], useNA = 'no')

  total_ran <- sum(singular_fits)

  singular_count <- if (is.na(singular_fits['1'])) 0 else singular_fits['1']
  singular_perc <- round(singular_count / total_ran * 100)

  vw_message('\nModel fit summary', verbose = verbose)
  vw_message(
    '* {.strong Singular model fits}: {singular_count} ({.warn {singular_perc}}%)',
    verbose = verbose
  )

  aic <- print_median_range(
    fitstats,
    2,
    'AIC',
    pad = 1,
    note = '* median [range]',
    verbose = verbose
  )
  cR2 <- print_median_range(
    fitstats,
    3,
    'Conditional R\u00b2',
    verbose = verbose
  )
  mR2 <- print_median_range(fitstats, 4, 'Marginal R\u00b2', verbose = verbose)

  icc <- lapply(seq_along(random_terms), function(i) {
    print_median_range(
      fitstats,
      (4L + i),
      paste('ICC', random_terms[i]),
      verbose = verbose
    )
  })
  names(icc) <- random_terms

  invisible(
    list(
      'Singular fits' = list(count = singular_count, percent = singular_perc),
      'AIC' = aic,
      'Conditional R\u00b2' = cR2,
      'Marginal R\u00b2' = mR2,
      'ICC' = icc
    )
  )
}


#' @title Print a summary of the (single-level) linear model fit
#' @description
#' Companion of `summarize_lmm_fit()` for [run_vw_lm()], whose `mfit`
#' matrix holds the statistics listed in `LM_FIT_STATS`.
#' @param fitstats An [bigstatsr::FBM] (or matrix) with one row per fit
#'   statistic, see `LM_FIT_STATS`.
#' @param verbose Logical (default `TRUE`).
#' @returns Invisibly, a named list with the median and range of each statistic.
#' @keywords internal
summarize_lm_fit <- function(fitstats, verbose = TRUE) {
  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way;
  # `print_median_range()` already returns its value whatever `verbose` is and
  # only gates the printing. Bailing out here left `model_fit: ~` in the yaml
  # of every run made with `verbose = FALSE`.

  vw_message('\nModel fit summary', verbose = verbose)

  pad <- max(nchar(LM_FIT_LABELS)) + 1L

  out <- lapply(seq_along(LM_FIT_STATS), function(i) {
    note <- if (i == 1) '* median [range]' else ''
    print_median_range(
      fitstats,
      i,
      LM_FIT_LABELS[[i]],
      pad = pad,
      note = note,
      verbose = verbose
    )
  })
  names(out) <- LM_FIT_LABELS

  invisible(out)
}


summarize_fastlmm_fit <- function(fitstats, verbose = TRUE) {
  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way;
  # `print_median_range()` already returns its value whatever `verbose` is and
  # only gates the printing. Bailing out here left `model_fit: ~` in the yaml
  # of every run made with `verbose = FALSE`.

  vw_message('\nModel fit summary', verbose = verbose)

  out <- list()

  for (i in seq_along(FASTLMM_FIT_STATS)) {
    stat <- FASTLMM_FIT_STATS[i]
    out[[stat]] <- print_median_range(
      fitstats,
      i,
      FASTLMM_FIT_LABELS[[stat]],
      pad = max(nchar(FASTLMM_FIT_LABELS)) + 1L,
      note = if (i == 1L) '* median [range]' else '',
      verbose = verbose
    )
  }

  # A variance ratio pinned at 0 means the random intercept added nothing there,
  # i.e. the vertex-wise equivalent of a singular fit in `lme4`
  lambda <- fitstats[1, ]
  n_fitted <- sum(!is.na(lambda))
  n_zero <- sum(lambda == 0, na.rm = TRUE)

  if (n_fitted > 0L) {
    vw_message(
      '* {.strong Zero random variance}: {n_zero}
               ({.warn {round(n_zero / n_fitted * 100)}}%)',
      verbose = verbose
    )
  }

  out[['n_zero_random_variance']] <- as.integer(n_zero)

  invisible(out)
}


#' @title Print one summary line per model term
#' @description
#' Shared loop of `summarize_model_est()` and `summarize_model_clusters()`:
#' it aligns the term names and marks the first line with `first_note`.
#' @param term_names Character vector of model term names.
#' @param first_note Annotation appended to the first line only.
#' @param print_fun A function of `(idx, name, pad, note)` that prints (and
#'   returns) the summary of one term.
#' @param verbose Logical.
#' @returns Invisibly, a named list with one element per term.
#' @keywords internal
summarize_terms <- function(term_names, first_note, print_fun, verbose = TRUE) {
  term_name_length <- max(nchar(term_names)) + 1L

  out <- list()

  vw_message('\nModel estimates', verbose = verbose)

  for (n in seq_along(term_names)) {
    note <- if (n == 1) first_note else ''
    term_name <- term_names[n]
    out[[term_name]] <- print_fun(n, term_name, term_name_length, note)
  }

  invisible(out)
}


summarize_model_est <- function(coef, term_names, verbose = TRUE) {
  summarize_terms(
    term_names,
    first_note = '* median [range]',
    print_fun = function(idx, name, pad, note) {
      print_median_range(
        mat = coef,
        idx = idx,
        name = name,
        pad = pad,
        note = note,
        verbose = verbose
      )
    },
    verbose = verbose
  )
}


summarize_model_clusters <- function(
  coef,
  clust,
  term_names,
  result_path,
  stack_paths = NULL,
  method = 'mcz',
  verbose = TRUE
) {
  if (verbose) {
    vw_message("\n{toupper(method)} cluster-wise correction", type = 'note')
  }

  summarize_terms(
    term_names,
    first_note = '* median coef [range]',
    print_fun = function(idx, name, pad, note) {
      print_cluster_stats(
        ocn_mat = clust,
        coef_mat = coef,
        idx = idx,
        name = name,
        result_path = result_path,
        stack_path = stack_paths[idx],
        method = method,
        pad = pad,
        note = note,
        verbose = verbose
      )
    },
    verbose = verbose
  )
}
