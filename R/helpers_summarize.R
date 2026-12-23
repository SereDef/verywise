# =============================================================================
# Console summaries printed at the end of a pipeline: model fit, estimates and
# significant clusters.
#
# Internal:
#   compute_median_range()
#   read_cluster_summary()
#   compute_cluster_stats()
#   print_median_range()
#   format_range_line()
#   format_range()
#   print_range_line()
#   format_cluster_line()
#   print_cluster_line()
#   format_fit_summary()
#   print_fit_summary()
#   print_lines()
#   render_markup()
#   escape_cli()
#   unescape_cli()
#   print_cluster_stats()
#   summarize_lmm_fit()
#   summarize_lm_fit()
#   summarize_fastlmm_fit()
#   summarize_terms()
#   summarize_model_est()
#   add_cluster_results()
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

  print_range_line(
    name,
    q,
    digits = digits,
    pad = pad,
    note = note,
    verbose = verbose
  )

  q
}


#' @title Console summary lines: format once, print anywhere
#'
#' @description
#' Every console summary is made of the same few lines. Each `format_*()`
#' function returns the cli markup of its line(s), with the values already in
#' it, from a summary already computed (by `compute_median_range()`, or read
#' back from a `.model.summary.yml`). The pipelines print the lines one by one
#' as they compute them (`print_range_line()`, `print_cluster_line()`,
#' `print_fit_summary()`); [summarize_results()] collects them and prints a
#' whole block with `print_lines()`, which is much faster for long overviews.
#' Either way the text is the same.
#'
#' @param name The label.
#' @param q A list with elements `min`, `median` and `max`.
#' @param digits Number of decimals shown.
#' @param pad Width the label is padded to.
#' @param note Annotation printed after the range.
#' @param verbose Logical.
#'
#' @returns `format_*()`: the markup, a character string (or, for
#'   `format_fit_summary()`, a vector named by bullet type). `print_*()`: their
#'   input, invisibly.
#'
#' @noRd
format_range_line <- function(name, q, digits = 4, pad = 15, note = '') {
  paste0(
    '{.strong ',
    escape_cli(name),
    '}:',
    pad_filler(name, pad),
    format_range(q, digits),
    ' {.time ',
    escape_cli(note),
    '}'
  )
}


#' @rdname format_range_line
#' @noRd
format_range <- function(q, digits = 4) {
  num <- function(x) {
    if (is.null(x)) {
      "NA"
    } else {
      formatC(as.numeric(x), digits = digits, format = 'f')
    }
  }
  paste0(
    '{.valnum ',
    num(q[['median']]),
    '} [{.valnum ',
    num(q[['min']]),
    '}, {.valnum ',
    num(q[['max']]),
    '}]'
  )
}


#' @rdname format_range_line
#' @noRd
print_range_line <- function(
  name,
  q,
  digits = 4,
  pad = 15,
  note = '',
  verbose = TRUE
) {
  vw_message(
    c('*' = format_range_line(name, q, digits, pad, note)),
    verbose = verbose
  )
  invisible(q)
}


#' @rdname format_range_line
#' @param n_clusters Number of clusters.
#' @param coverage Optional percentage of the surface covered by the clusters,
#'   shown after the count.
#' @noRd
format_cluster_line <- function(
  name,
  n_clusters,
  q = NULL,
  coverage = NULL,
  digits = 4,
  pad = 15,
  note = ''
) {
  line <- paste0(
    '{.strong ',
    escape_cli(name),
    '}:',
    pad_filler(name, pad),
    n_clusters,
    ' clusters',
    pad_filler(n_clusters, 3L, min = 0L),
    '|'
  )

  if (!is.null(coverage)) {
    cov_txt <- formatC(coverage, digits = 1, format = 'f')
    line <- paste0(
      line,
      pad_filler(cov_txt, 6L, min = 0L),
      cov_txt,
      '% of surface |'
    )
  }

  if (n_clusters > 0 && !is.null(q)) {
    line <- paste0(
      line,
      ' ',
      format_range(q, digits),
      ' {.time ',
      escape_cli(note),
      '}'
    )
  }

  line
}


#' @rdname format_range_line
#' @noRd
print_cluster_line <- function(..., verbose = TRUE) {
  vw_message(c('*' = format_cluster_line(...)), verbose = verbose)
  invisible(NULL)
}


#' @title Format and print a model fit summary
#'
#' @description
#' The `model_fit` list of a run, as the `summarize_*_fit()` functions compute
#' it and as it is stored in the `.model.summary.yml`. This is what the
#' pipelines print at the end of a run, and what [summarize_results()] prints
#' from the yml, so the two always match.
#'
#' The layout is told apart by the names in `fit`: the mixed models fitted
#' with `lme4` have `Singular fits` and `ICC` entries; [run_vw_lm()] uses the
#' labels in `LM_FIT_LABELS`; [run_vw_fastlmm()] and [run_vw_fed_aggr()] the
#' names in `FASTLMM_FIT_STATS`, plus `n_zero_random_variance`. Statistics of
#' older runs (e.g. `sigma2`, `tau2`) are shown under their own name.
#'
#' @param fit The `model_fit` list.
#' @param n_fitted Number of vertices fitted, for the percentage of zero
#'   random variance (closed-form mixed models only). Not shown when `NULL`.
#' @param verbose Logical.
#'
#' @returns `format_fit_summary()`: the lines, named `"*"` (bullets) for
#'   [cli::cli_bullets()]. `print_fit_summary()`: `fit`, invisibly.
#'
#' @noRd
format_fit_summary <- function(fit, n_fitted = NULL) {
  note <- '* median [range]'

  if (!is.null(fit[['Singular fits']])) {
    sing <- fit[['Singular fits']]
    lines <- paste0(
      '{.strong Singular model fits}: ',
      sing$count,
      ' ({.warn ',
      sing$percent,
      '}%)'
    )
    lines <- c(
      lines,
      format_range_line('AIC', fit[['AIC']], pad = 1, note = note)
    )
    for (stat in c('Conditional R\u00b2', 'Marginal R\u00b2')) {
      if (!is.null(fit[[stat]])) {
        lines <- c(lines, format_range_line(stat, fit[[stat]]))
      }
    }
    for (grp in names(fit[['ICC']])) {
      lines <- c(
        lines,
        format_range_line(paste('ICC', grp), fit[['ICC']][[grp]])
      )
    }
    return(stats::setNames(lines, rep('*', length(lines))))
  }

  stats <- setdiff(names(fit), 'n_zero_random_variance')
  labels <- ifelse(
    stats %in% names(FASTLMM_FIT_LABELS),
    FASTLMM_FIT_LABELS[stats],
    stats
  )
  pad <- max(nchar(labels), 0L) + 1L

  lines <- vapply(
    seq_along(stats),
    \(i) {
      format_range_line(
        labels[[i]],
        fit[[stats[i]]],
        pad = pad,
        note = if (i == 1L) note else ''
      )
    },
    character(1)
  )

  n_zero <- fit[['n_zero_random_variance']]
  if (!is.null(n_zero) && !is.null(n_fitted) && n_fitted > 0L) {
    lines <- c(
      lines,
      paste0(
        '{.strong Zero random variance}: ',
        n_zero,
        ' ({.warn ',
        round(n_zero / n_fitted * 100),
        '}%)'
      )
    )
  }

  stats::setNames(lines, rep('*', length(lines)))
}


#' @rdname format_fit_summary
#' @noRd
print_fit_summary <- function(fit, n_fitted = NULL, verbose = TRUE) {
  if (!verbose || !length(fit)) {
    return(invisible(fit))
  }
  vw_message('\nModel fit summary')
  vw_message(format_fit_summary(fit, n_fitted))
  invisible(fit)
}


#' @title Print a block of console summary lines at once
#'
#' @description
#' For long overviews ([summarize_results()]). cli parses the inline markup of
#' every line, which costs several milliseconds a line and adds up to seconds
#' for a project. The few styles the summary lines use are rendered here with
#' cli's own style functions instead (the same ANSI codes, and none when the
#' console has no colours), and the block is printed with one
#' [cli::cli_verbatim()] call.
#'
#' @param lines Character vector of markup, as the `format_*()` functions
#'   return it, named by bullet type: `"*"` (bullet), `"i"` (info), `"!"`
#'   (warning) or `" "` (indented).
#'
#' @noRd
print_lines <- function(lines) {
  if (!length(lines)) {
    return(invisible(NULL))
  }
  type <- names(lines) %||% rep("", length(lines))
  prefix <- vapply(
    type,
    \(t) {
      switch(
        t,
        "*" = paste0(cli::col_cyan(cli::symbol$bullet), " "),
        "i" = paste0(cli::col_cyan(cli::symbol$info), " "),
        "!" = paste0(cli::col_yellow("!"), " "),
        " " = "  ",
        ""
      )
    },
    character(1)
  )
  # cli trims what an empty span leaves at the end of a line
  text <- sub(" +$", "", render_markup(unname(lines)))
  cli::cli_verbatim(paste0(prefix, text))
  invisible(NULL)
}


#' @title Render the inline markup of the summary lines
#'
#' @description
#' The spans used by the `format_*()` functions, styled as `VW_THEME` and cli
#' style them: `.strong` (bold), `.valnum` (bold blue), `.time` (italic
#' silver), `.warn` (orange) and `.code` (in backticks). Doubled braces are
#' literal braces.
#'
#' @param x Character vector of markup.
#'
#' @returns The rendered strings.
#'
#' @noRd
render_markup <- function(x) {
  orange <- cli::make_ansi_style("orange")
  style <- list(
    strong = cli::style_bold,
    valnum = \(s) cli::style_bold(cli::col_blue(s)),
    time = \(s) cli::style_italic(cli::col_silver(s)),
    warn = orange,
    code = \(s) paste0("`", s, "`")
  )
  rx <- "\\{\\.(strong|valnum|time|warn|code) ((?:[^{}]|\\{\\{|\\}\\})*)\\}"

  vapply(
    x,
    \(line) {
      m <- gregexpr(rx, line, perl = TRUE)
      spans <- regmatches(line, m)[[1]]
      if (length(spans)) {
        cls <- sub(rx, "\\1", spans, perl = TRUE)
        txt <- unescape_cli(sub(rx, "\\2", spans, perl = TRUE))
        rendered <- vapply(
          seq_along(spans),
          \(k) {
            if (nzchar(txt[k])) as.character(style[[cls[k]]](txt[k])) else ""
          },
          character(1)
        )
        # The text between the spans
        parts <- regmatches(line, m, invert = TRUE)[[1]]
        parts <- unescape_cli(parts)
        out <- parts[1]
        for (k in seq_along(rendered)) {
          out <- paste0(out, rendered[k], parts[k + 1L])
        }
        out
      } else {
        unescape_cli(line)
      }
    },
    character(1),
    USE.NAMES = FALSE
  )
}


#' @title Escape braces so that text is printed as is by cli
#' @noRd
escape_cli <- function(x) {
  gsub("([{}])", "\\1\\1", x)
}


#' @rdname escape_cli
#' @noRd
unescape_cli <- function(x) {
  gsub("([{}])\\1", "\\1", x)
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

  print_cluster_line(
    name,
    n_clusters = clust_stats[['n_clusters']],
    q = clust_stats[['coef_summary']],
    digits = digits,
    pad = pad,
    note = note,
    verbose = verbose
  )

  clust_stats
}


summarize_lmm_fit <- function(fitstats, random_terms, verbose = TRUE) {
  # NOTE: no early return on `verbose`. These statistics also go into the
  # `.model.summary.yml`, so they have to be *computed* either way; only the
  # printing, in `print_fit_summary()`, is gated. Bailing out here left
  # `model_fit: ~` in the yaml of every run made with `verbose = FALSE`.

  # Row 1: singular fits
  singular_fits <- table(fitstats[1, ], useNA = 'no')
  total_ran <- sum(singular_fits)
  singular_count <- if (is.na(singular_fits['1'])) 0 else singular_fits['1']
  singular_perc <- round(singular_count / total_ran * 100)

  icc <- lapply(seq_along(random_terms), function(i) {
    compute_median_range(fitstats[4L + i, ], digits = 4)
  })
  names(icc) <- random_terms

  out <- list(
    'Singular fits' = list(count = singular_count, percent = singular_perc),
    'AIC' = compute_median_range(fitstats[2, ], digits = 4),
    'Conditional R\u00b2' = compute_median_range(fitstats[3, ], digits = 4),
    'Marginal R\u00b2' = compute_median_range(fitstats[4, ], digits = 4),
    'ICC' = icc
  )

  print_fit_summary(out, verbose = verbose)

  invisible(out)
}


#' @title Print a summary of the (single-level) linear model fit
#' @description
#' Companion of `summarize_lmm_fit()` for [run_vw_lm()], whose `mfit`
#' matrix holds the statistics listed in `LM_FIT_STATS`.
#' @param fitstats An [bigstatsr::FBM] (or matrix) with one row per fit
#'   statistic, see `LM_FIT_STATS`.
#' @param verbose Logical (default `TRUE`).
#' @returns Invisibly, a named list with the median and range of each statistic.
#' @noRd
summarize_lm_fit <- function(fitstats, verbose = TRUE) {
  # NOTE: computed whatever `verbose` is, see `summarize_lmm_fit()`
  out <- lapply(seq_along(LM_FIT_STATS), function(i) {
    compute_median_range(fitstats[i, ], digits = 4)
  })
  names(out) <- LM_FIT_LABELS

  print_fit_summary(out, verbose = verbose)

  invisible(out)
}


summarize_fastlmm_fit <- function(fitstats, verbose = TRUE) {
  # NOTE: computed whatever `verbose` is, see `summarize_lmm_fit()`
  out <- lapply(seq_along(FASTLMM_FIT_STATS), function(i) {
    compute_median_range(fitstats[i, ], digits = 4)
  })
  names(out) <- FASTLMM_FIT_STATS

  # A variance ratio pinned at 0 means the random intercept added nothing there,
  # i.e. the vertex-wise equivalent of a singular fit in `lme4`
  lambda <- fitstats[1, ]
  n_fitted <- sum(!is.na(lambda))
  out[['n_zero_random_variance']] <- as.integer(sum(lambda == 0, na.rm = TRUE))

  print_fit_summary(out, n_fitted = n_fitted, verbose = verbose)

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
#' @noRd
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
  out <- summarize_terms(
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

  # One entry per term, which each correction then extends, see
  # `add_cluster_results()`
  invisible(lapply(out, \(q) list(coef_summary = q)))
}


#' @title Add one correction's clusters to the per-term results summary
#'
#' @description
#' The `results` field of the model summary has one entry per model term:
#' `coef_summary`, then, for each cluster-forming correction that ran on that
#' term, `n_<method>_clusters` and (when there is at least one cluster)
#' `<method>_cluster_summary`, with `<method>` one of `mcz`, `rft` or `tfce`.
#' Terms a correction did not run on (TFCE only corrects the terms in
#' `tfce_control(terms = )`) get no keys for it.
#'
#' @param results The per-term list built by `summarize_model_est()`.
#' @param method_results One correction's per-term list, each element holding
#'   `n_clusters` and, optionally, `cluster_summary`.
#' @param method The correction's name.
#'
#' @returns `results`, extended.
#'
#' @noRd
add_cluster_results <- function(results, method_results, method) {
  for (term in names(method_results)) {
    r <- method_results[[term]]
    results[[term]][[paste0("n_", method, "_clusters")]] <- r[["n_clusters"]]
    results[[term]][[paste0(method, "_cluster_summary")]] <-
      r[["cluster_summary"]]
  }
  results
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
