.compute_median_range <- function(vec, digits) {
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
.read_cluster_summary <- function(file) {

  lines <- readLines(file, warn = FALSE)

  # The last commented line before the data is the column header
  header_line <- grep("^#\\s*ClusterNo", lines, value = TRUE)

  tab <- utils::read.table(file)

  if (length(header_line) != 1L) {
    vw_message(c("!" = "Could not find the column header in
                        {.file {basename(file)}}.",
                 "i" = "Reporting the cluster summary without column names."))
    return(tab)
  }

  nms <- strsplit(trimws(sub("^#\\s*", "", header_line)), "\\s+")[[1]]

  if (length(nms) != ncol(tab)) {
    vw_message(c("!" = "{.file {basename(file)}} has {ncol(tab)} columns but
                        {length(nms)} header names.",
                 "i" = "Reporting the cluster summary without column names."))
    return(tab)
  }

  names(tab) <- nms
  tab
}


.compute_cluster_stats <- function(ocn, coef, idx, result_path,
                                   stack_path = NULL,
                                   method = 'mcz', digits = 4) {

  clust <- ocn[idx, ]
  betas <- coef[idx, ]

  n_clusters <- if (is.null(clust)) 0L else max(clust, na.rm = TRUE)

  out <- list(n_clusters = as.integer(n_clusters),
              coef_summary = .compute_median_range(vec=betas, digits=digits))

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

    fs_summary_file <- list.files(path=dirname(stack_path),
      pattern = paste0("^", stack_rx, '\\.', infix, '.*\\.cluster\\.summary$'),
      full.names = TRUE)

    if (length(fs_summary_file) != 1L) {
      vw_message(c('!' = 'Expected exactly 1 {method} cluster summary for stack {idx}',
                   'i' = '{length(fs_summary_file)} found: {fs_summary_file}',
                   '>' = 'Skipping summary.'))
    } else {

      fs_summary <- .read_cluster_summary(fs_summary_file)

      # Coefficient distribution within each cluster. Vertices not in any
      # cluster are labelled 0; drop that group explicitly rather than by
      # position, since it is absent when every masked vertex is in a cluster.
      my_summary <- tapply(betas, clust, summary)
      my_summary <- my_summary[names(my_summary) != "0"]

      comb_summary <- cbind(fs_summary,
                            as.data.frame(do.call(rbind, my_summary)))

      # The cluster-wise p-value column is named after the method that produced
      # it: `CWP` for the Monte Carlo simulations, `GRFCWP` for random field
      # theory. Everything else is shared, see `.read_cluster_summary()`.
      p_col <- intersect(c("CWP", "GRFCWP"), names(comb_summary))[1]

      summary_map <- c('cluster_id' = 'ClusterNo',
                       'cluster_size' = 'NVtxs',
                       'cluster_area' = 'Size(mm^2)',
                       'cluster_p' = p_col,
                       'peak_id' = 'VtxMax',
                       'peak_ROI' = 'Annot',
                       'min_coef' = 'Min.',
                       'median_coef' = 'Median',
                       'max_coef' = 'Max.')

      missing_cols <- setdiff(summary_map, names(comb_summary))

      if (length(missing_cols)) {
        vw_message(c('!' = 'Unexpected {method} cluster summary layout: missing
                            {.val {missing_cols}}.',
                     '>' = 'Reporting the raw summary table instead.'))
        out[['cluster_summary']] <- comb_summary
      } else {
        out[['cluster_summary']] <- stats::setNames(comb_summary[summary_map],
                                                    names(summary_map))
      }
    }
  }
  out
}

.print_median_range <- function(mat, idx=NULL, name='',
  digits = 4, pad = 15, note = '', verbose = TRUE) {

  vec <- if (is.null(idx)) mat else mat[idx, ]
  
  q <- .compute_median_range(vec=vec, digits=digits)
  
  n_space <- pad - cli::ansi_nchar(name, type = 'width')
  filler  <- strrep('\u00a0', max(n_space, 1))

  vw_message("* {.strong {name}}:{filler}{.val {cli_round(q[['median']], digits)}}
  [{.val {cli_round(q[['min']], digits)}}, {.val {cli_round(q[['max']], digits)}}]
  {.time {note}}", verbose = verbose)

  q
}

.print_cluster_stats <- function(ocn_mat, coef_mat, idx, name='', result_path='.',
     stack_path = NULL, method = 'mcz', digits = 4, pad = 15, note = '',
     verbose = TRUE) {

  clust_stats <- .compute_cluster_stats(ocn=ocn_mat, coef=coef_mat, idx=idx,
    result_path=result_path, stack_path=stack_path, method=method, digits=digits)

  n_clusters <- clust_stats[['n_clusters']]
  q <- clust_stats[['coef_summary']]

  n_space <- pad - cli::ansi_nchar(name, type = 'width')
  filler  <- strrep('\u00a0', max(n_space, 1))
  filler2 <- strrep('\u00a0', 3 - cli::ansi_nchar(n_clusters, type = 'width'))

  msg <- '* {.strong {name}}:{filler}{n_clusters} clusters{filler2}|'

  if (n_clusters > 0) {
    msg <- paste(msg, "{.val {cli_round(q[['median']], digits)}} [{.val {cli_round(q[['min']], digits)}}, {.val {cli_round(q[['max']], digits)}}] {.time {note}}")
  }
  
  vw_message(msg, verbose = verbose)

  clust_stats
}

vw_summarize_model_fit <- function(fitstats, random_terms, verbose = TRUE){

  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way;
  # `.print_median_range()` already returns its value whatever `verbose` is and
  # only gates the printing. Bailing out here left `model_fit: ~` in the yaml
  # of every run made with `verbose = FALSE`.

  # Row 1: singular fits -------------------------------------------------------------
  singular_fits <- table(fitstats[1, ], useNA = 'no')

  total_ran <- sum(singular_fits)

  singular_count <- if (is.na(singular_fits['1'])) 0 else singular_fits['1']
  singular_perc <- round(singular_count / total_ran * 100)

  vw_message('\nModel fit summary', verbose = verbose)
  vw_message('* {.strong Singular model fits}: {singular_count} ({.warn {singular_perc}}%)',
             verbose = verbose)

  aic <- .print_median_range(fitstats, 2, 'AIC', pad = 1, note = '* median [range]',
                             verbose = verbose)
  cR2 <- .print_median_range(fitstats, 3, 'Conditional R\u00b2', verbose = verbose)
  mR2 <- .print_median_range(fitstats, 4, 'Marginal R\u00b2', verbose = verbose)

  icc <- lapply(seq_along(random_terms), function(i) {
    .print_median_range(fitstats, (4L + i), paste('ICC', random_terms[i]),
                        verbose = verbose)
  })
  names(icc) <- random_terms

  invisible(
    list('Singular fits' = list(count = singular_count, percent = singular_perc),
        'AIC' = aic, 'Conditional R\u00b2' = cR2 , 'Marginal R\u00b2' = mR2, 
        'ICC' = icc)
  )
}

#' @title Print a summary of the (single-level) linear model fit
#' @description
#' Companion of `vw_summarize_model_fit()` for [run_vw_lm()], whose `mfit`
#' matrix holds the statistics listed in `LM_FIT_STATS`.
#' @param fitstats An [bigstatsr::FBM] (or matrix) with one row per fit
#'   statistic, see `LM_FIT_STATS`.
#' @param verbose Logical (default `TRUE`).
#' @returns Invisibly, a named list with the median and range of each statistic.
#' @keywords internal
vw_summarize_lm_fit <- function(fitstats, verbose = TRUE){

  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way;
  # `.print_median_range()` already returns its value whatever `verbose` is and
  # only gates the printing. Bailing out here left `model_fit: ~` in the yaml
  # of every run made with `verbose = FALSE`.

  vw_message('\nModel fit summary', verbose = verbose)

  pad <- max(nchar(LM_FIT_LABELS)) + 1L

  out <- lapply(seq_along(LM_FIT_STATS), function(i) {
    note <- if (i == 1) '* median [range]' else ''
    .print_median_range(fitstats, i, LM_FIT_LABELS[[i]], pad = pad,
                        note = note, verbose = verbose)
  })
  names(out) <- LM_FIT_LABELS

  invisible(out)
}

#' @title Print one summary line per model term
#' @description
#' Shared loop of `vw_summarize_model_est()` and `vw_summarize_model_clusters()`:
#' it aligns the term names and marks the first line with `first_note`.
#' @param term_names Character vector of model term names.
#' @param first_note Annotation appended to the first line only.
#' @param print_fun A function of `(idx, name, pad, note)` that prints (and
#'   returns) the summary of one term.
#' @param verbose Logical.
#' @returns Invisibly, a named list with one element per term.
#' @keywords internal
.summarize_terms <- function(term_names, first_note, print_fun, verbose = TRUE) {

  term_name_length <- max(nchar(term_names)) + 1L

  out <- list()

  vw_message('\nModel estimates', verbose = verbose)

  for (n in seq_along(term_names)){
    note <- if (n == 1) first_note else ''
    term_name <- term_names[n]
    out[[term_name]] <- print_fun(n, term_name, term_name_length, note)
  }

  invisible(out)
}

vw_summarize_model_est <- function(coef, term_names, verbose = TRUE) {

  .summarize_terms(term_names, first_note = '* median [range]',
    print_fun = function(idx, name, pad, note) {
      .print_median_range(mat = coef, idx = idx, name = name, pad = pad,
                          note = note, verbose = verbose)
    }, verbose = verbose)
}

vw_summarize_model_clusters <- function(coef, clust, term_names, result_path,
                                        stack_paths = NULL,
                                        method = 'mcz', verbose = TRUE) {

  if (verbose) {
    vw_message("\n{toupper(method)} cluster-wise correction", type = 'note')
  }

  .summarize_terms(term_names, first_note = '* median coef [range]',
    print_fun = function(idx, name, pad, note) {
      .print_cluster_stats(ocn_mat = clust, coef_mat = coef, idx = idx,
                           name = name, result_path = result_path,
                           stack_path = stack_paths[idx],
                           method = method, pad = pad,
                           note = note, verbose = verbose)
    }, verbose = verbose)
}

#' Summarise output directory: measures × hemispheres per subdirectory
#'
#' @param outp_dir Path to the top-level output directory
#' @return Invisibly returns a named list: one element per subdir, each
#'   containing a named list of measures → character vector of hemispheres
#' 
#' @export
#' 
vw_summarize_outp_dir <- function(outp_dir) {

  files <- list.files(outp_dir, recursive = TRUE)

  # Parse only files matching {subdir}/{hemi}.{measure}.* 
  parsed <- regmatches(files, 
    regexec('^(?:([^/]+)/)?([lr]h)\\.([^.]+)\\.', files, perl = TRUE))
  parsed <- Filter(function(x) length(x) == 4L, parsed)

  if (!length(parsed)) {
    vw_message('! No matching files found in: {.file {outp_dir}}')
    return(invisible(NULL))
  }

  df <- data.frame(
    subdir = vapply(parsed, function(x) if (nzchar(x[2])) x[2] else basename(outp_dir), character(1)),
    hemi = vapply(parsed, `[[`, character(1), 3L),
    measure = vapply(parsed, `[[`, character(1), 4L),
    stringsAsFactors = FALSE)

  # Build result: named list[subdir] -> named list[measure] -> hemi vector
  result <- lapply(
    split(df, df$subdir),
    function(d) lapply(
      split(d, d$measure),
      function(m) sort(unique(m$hemi))
    )
  )

  cli::cli_rule()
  vw_message('Results directory: {.file {outp_dir}}')
  cli::cli_rule()

  for (subdir in names(result)) {
    vw_message('{.strong {subdir}}')
    measures <- result[[subdir]]

    # compute max measure name width for alignment
    max_w <- max(nchar(measures))

    for (measure in names(measures)) {
      hemis <- measures[[measure]]
      hemi_str <- paste(
        ifelse(hemis == 'lh', cli::col_blue('[lh]'), cli::col_red('[rh]')),
        collapse = '  '
      )
      n_space <- 12 - cli::ansi_nchar(measure, type = 'width')
      filler  <- strrep('\u00a0', max(n_space, 1))
      vw_message(c('*' = '{measure}{filler}{hemi_str}'))
    }
    cat('\n')
  }

  invisible(result)
}

#' @title Print difference map summary statistics
#' @keywords internal
.print_diff_stats <- function(all_diff, label_a, label_b, digits = 3, pad = 8) {

  qs <- stats::quantile(all_diff, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)

  stat_vals <- round(
    c(Min = qs[[1]], Q1 = qs[[2]], Median = qs[[3]],
      Mean = mean(all_diff, na.rm = TRUE), Q3 = qs[[4]], Max = qs[[5]]), digits)
  
  stat_length <- max(pad, max(nchar(stat_vals)) + 2L)

  n_finite <- sum(is.finite(all_diff))

  # Pad to a fixed width with non-breaking spaces (regular spaces get
  # collapsed/trimmed by cli's bullet rendering -- see .print_median_range()
  # and the filler <- strrep('\u00a0', ...) convention used throughout this file)
  filler <- function(x, pad=stat_length) {
    n_space <- pad - cli::ansi_nchar(x, type = 'width')
    strrep('\u00a0', max(n_space, 1))
  }

  header <- paste(vapply(names(stat_vals), 
    function(nm) paste0(filler(nm), nm), character(1)), collapse = '')
  
  values <- paste(
    vapply(names(stat_vals), function(nm) {
      plain <- cli::cli_format(cli_round(stat_vals[[nm]], digits))
      paste0(filler(plain), "{.val {cli_round(stat_vals[['", nm, "']], digits)}}")
    }, character(1)),
    collapse = '')
  
  vw_message(c(
    'i' = 'Difference map: {.strong {label_a}} - {.strong {label_b}} ({.val {n_finite}} vertices)',
    ' ' = '{header}',
    ' ' = values
  ))

  invisible(list(stats = stat_vals, n_finite = n_finite))
}

#' @title Print one cutoff line (or pair of lines) for a difference map
#' @keywords internal
.print_diff_cutoff <- function(all_diff, cutoff, label_a, label_b, n_finite) {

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
vw_summarize_fastlmm_fit <- function(fitstats, verbose = TRUE){

  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way;
  # `.print_median_range()` already returns its value whatever `verbose` is and
  # only gates the printing. Bailing out here left `model_fit: ~` in the yaml
  # of every run made with `verbose = FALSE`.

  vw_message('\nModel fit summary', verbose = verbose)

  out <- list()

  for (i in seq_along(FASTLMM_FIT_STATS)) {
    stat <- FASTLMM_FIT_STATS[i]
    out[[stat]] <- .print_median_range(
      fitstats, i, FASTLMM_FIT_LABELS[[stat]],
      pad = max(nchar(FASTLMM_FIT_LABELS)) + 1L,
      note = if (i == 1L) '* median [range]' else '',
      verbose = verbose)
  }

  # A variance ratio pinned at 0 means the random intercept added nothing there,
  # i.e. the vertex-wise equivalent of a singular fit in `lme4`
  lambda <- fitstats[1, ]
  n_fitted <- sum(!is.na(lambda))
  n_zero <- sum(lambda == 0, na.rm = TRUE)

  if (n_fitted > 0L) {
    vw_message('* {.strong Zero random variance}: {n_zero}
               ({.warn {round(n_zero / n_fitted * 100)}}%)', verbose = verbose)
  }

  out[['n_zero_random_variance']] <- as.integer(n_zero)

  invisible(out)
}
