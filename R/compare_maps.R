# =============================================================================
# Compare vertex-wise maps: their difference (vw_diff()), spatial correlation
# (vw_corr()) and cluster overlap (vw_overlap()); the fit of two models
# (compare_fit()); and the difference between two terms of one model, tested
# at every vertex (vw_contrast()).
#
# Exported:
#   vw_diff()
#   vw_corr()
#   vw_overlap()
#   compare_fit()
#   vw_contrast()
# Internal:
#   compute_hemi_diff()
#   print_diff_stats()
#   print_diff_cutoff()
#   pair_hemi_maps()
#   analysis_mask()
#   read_model_summary()
#   check_reml_comparison()
#   parse_cov_terms()
#   contrast_df()
# =============================================================================

#' Compute vertex-wise differences between two maps
#'
#' @description
#' Calculates the difference (`a - b`) between two cortical surface maps, for
#' each hemisphere, and prints a summary of it: the distribution of the
#' difference and the number of vertices where `a` is lower or higher than
#' `b` (by more than each of `cutoffs`).
#'
#' @param a,b The two maps. Each is a `list(lh = , rh = )` whose elements are
#'   numeric vectors or paths of `.mgh` files (e.g. one element of
#'   [get_maps()]), or a single vector or path. A single path is assigned to
#'   the hemisphere its file name starts with; a single vector is treated as
#'   one hemisphere.
#' @param lh_a,lh_b,rh_a,rh_b Alternatively, the maps one hemisphere at a
#'   time (numeric vectors or file paths). Not with `a` and `b`.
#' @param label_a,label_b Names of the two maps in the printed summary.
#' @param cutoffs Numeric vector of absolute-difference thresholds to report,
#'   in addition to the base `a < b` comparison at 0. For each nonzero cutoff
#'   `c`, prints the count/percentage of vertices where `a` exceeds `b` by more
#'   than `c`, and where `b` exceeds `a` by more than `c`. `0` is always
#'   included even if not explicitly passed. Default: `0`.
#' @param digits Integer, number of decimal places for the summary statistics
#'   row. Default: `3`.
#' @param verbose Logical. Print the summary (default `TRUE`).
#'
#' @return A named list containing `lh` and `rh` numeric vectors representing
#'   the calculated differences (`a - b`), `NULL` for a hemisphere not given.
#'
#' @seealso [plot_vw_diff()] to draw the difference, [compare_fit()] to
#'   compare the fit of two models, and `vignette("08-inspect-results")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' aic <- get_maps("path/to/results", "aic", model = c("agesqr", "sexint"),
#'                 measure = "area")
#' vw_diff(aic$agesqr, aic$sexint, label_a = "agesqr", label_b = "sexint",
#'         cutoffs = c(0, 2))
#'
#' @export
#'
vw_diff <- function(
  a = NULL,
  b = NULL,
  lh_a = NULL,
  lh_b = NULL,
  rh_a = NULL,
  rh_b = NULL,
  label_a = "a",
  label_b = "b",
  cutoffs = 0,
  digits = 3,
  verbose = TRUE
) {
  if (!is.null(a) || !is.null(b)) {
    if (!is.null(lh_a) || !is.null(lh_b) || !is.null(rh_a) || !is.null(rh_b)) {
      vw_error(
        "Give the maps either as {.arg a} and {.arg b}, or one hemisphere at a
         time ({.arg lh_a}, {.arg lh_b}, ...), not both."
      )
    }
    a <- resolve_hemi_maps(a, default_hemi = "lh")
    b <- resolve_hemi_maps(b, default_hemi = "lh")
    lh_diff <- compute_hemi_diff(a$lh, b$lh, "lh")
    rh_diff <- compute_hemi_diff(a$rh, b$rh, "rh")
  } else {
    lh_diff <- compute_hemi_diff(resolve_map(lh_a), resolve_map(lh_b), "lh")
    rh_diff <- compute_hemi_diff(resolve_map(rh_a), resolve_map(rh_b), "rh")
  }

  if (verbose) {
    all_diff <- c(lh_diff, rh_diff)

    diff_summary <- print_diff_stats(
      all_diff,
      label_a = label_a,
      label_b = label_b,
      digits = digits
    )

    for (cutoff in sort(unique(c(0, cutoffs)))) {
      print_diff_cutoff(
        all_diff,
        cutoff = cutoff,
        label_a = label_a,
        label_b = label_b,
        n_finite = diff_summary$n_finite
      )
    }
  }

  list('lh' = lh_diff, 'rh' = rh_diff)
}


#' @title Spatial correlation between two maps
#'
#' @description
#' How similar two maps are, vertex by vertex: the correlation of their values
#' over the vertices where both are finite, per hemisphere and over both. Use
#' it to ask, for example, whether a term has the same spatial pattern in two
#' models or two samples.
#'
#' @inheritParams vw_diff
#' @param method `"pearson"` (default) or `"spearman"`.
#' @param mask `"cortex"` (default) leaves out the vertices of the medial
#'   wall, which are not analysed and would otherwise count as matching
#'   values; `"none"` uses every vertex. With `"cortex"` the hemisphere of
#'   each map must be known: give the maps as `list(lh = , rh = )` or as
#'   `lh.`/`rh.` file paths.
#'
#' @details
#' There is no p-value on purpose. Neighbouring vertices are not independent
#' (the maps are smooth), so the usual test of a correlation, which assumes
#' as many independent observations as vertices, would make almost any
#' correlation "significant". A spatial permutation ("spin") test is needed
#' for that.
#'
#' @returns A named numeric vector, the correlation for `lh`, `rh` and
#'   `both` (`NA` where a hemisphere is missing), with attribute `n`, the
#'   number of vertices each is computed over.
#'
#' @seealso [vw_overlap()] for cluster maps, and
#'   `vignette("08-inspect-results")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' b <- get_maps("path/to/results", "coef", term = "age",
#'               model = c("agesqr", "sexint"), measure = "area")
#' vw_corr(b$`agesqr/age`, b$`sexint/age`)
#'
#' @export
#'
vw_corr <- function(
  a,
  b,
  method = c("pearson", "spearman"),
  mask = c("cortex", "none"),
  label_a = "a",
  label_b = "b",
  verbose = TRUE
) {
  method <- match.arg(method)
  mask <- match.arg(mask)

  maps <- pair_hemi_maps(a, b, need_hemi = mask == "cortex")

  r <- c(lh = NA_real_, rh = NA_real_, both = NA_real_)
  n <- c(lh = 0L, rh = 0L, both = 0L)
  pooled_a <- pooled_b <- numeric()

  for (h in names(maps)) {
    x <- maps[[h]]$a
    y <- maps[[h]]$b
    keep <- is.finite(x) & is.finite(y) & analysis_mask(h, length(x), mask)
    n[[h]] <- sum(keep)
    if (n[[h]] > 2L) {
      r[[h]] <- stats::cor(x[keep], y[keep], method = method)
    }
    pooled_a <- c(pooled_a, x[keep])
    pooled_b <- c(pooled_b, y[keep])
  }
  n[["both"]] <- length(pooled_a)
  if (length(names(maps)) == 2L && n[["both"]] > 2L) {
    r[["both"]] <- stats::cor(pooled_a, pooled_b, method = method)
  } else if (length(names(maps)) == 1L) {
    r[["both"]] <- r[[names(maps)]]
  }

  if (verbose) {
    lines <- c(
      "i" = paste0(
        "Correlation (",
        method,
        ") between {.strong ",
        escape_cli(label_a),
        "} and {.strong ",
        escape_cli(label_b),
        "}",
        if (mask == "cortex") ", over the cortex" else ""
      )
    )
    for (h in c(names(maps), if (length(maps) == 2L) "both")) {
      lines <- c(
        lines,
        "*" = paste0(
          "{.strong ",
          h,
          "}:",
          pad_filler(h, 5L),
          "r = {.valnum ",
          formatC(r[[h]], digits = 3, format = "f"),
          "} (",
          n[[h]],
          " vertices)"
        )
      )
    }
    print_lines(lines)
  }

  structure(r, n = n)
}


#' @title Overlap between two cluster maps
#'
#' @description
#' How much two sets of significant clusters overlap, as the Dice coefficient
#' (2|A ∩ B| / (|A| + |B|): 0 when they share no vertex, 1 when they are the
#' same vertices), per hemisphere and over both. Any non-zero value counts as
#' "in a cluster", so it works with any `.sig.ocn.mgh` cluster map, from any
#' correction, or with a logical mask.
#'
#' @inheritParams vw_diff
#'
#' @returns A named numeric vector, the Dice coefficient for `lh`, `rh` and
#'   `both` (`NA` where a hemisphere is missing, or neither map has any
#'   cluster), with attributes `jaccard` (|A ∩ B| / |A ∪ B|, likewise) and
#'   `counts`, a matrix of the number of vertices in `a`, in `b` and in both.
#'
#' @seealso [vw_corr()] for maps of values, and
#'   `vignette("08-inspect-results")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' cl <- get_maps("path/to/results", "mcz.clusters", term = "age",
#'                model = c("agesqr", "sexint"), measure = "area")
#' vw_overlap(cl$`agesqr/age`, cl$`sexint/age`)
#'
#' @export
#'
vw_overlap <- function(a, b, label_a = "a", label_b = "b", verbose = TRUE) {
  maps <- pair_hemi_maps(a, b, need_hemi = FALSE)

  rows <- c("lh", "rh", "both")
  counts <- matrix(
    0L,
    nrow = 3,
    ncol = 3,
    dimnames = list(rows, c("a", "b", "both"))
  )

  for (h in names(maps)) {
    in_a <- is.finite(maps[[h]]$a) & maps[[h]]$a != 0
    in_b <- is.finite(maps[[h]]$b) & maps[[h]]$b != 0
    counts[h, ] <- c(sum(in_a), sum(in_b), sum(in_a & in_b))
  }
  counts["both", ] <- colSums(counts[c("lh", "rh"), , drop = FALSE])

  dice <- jaccard <- stats::setNames(rep(NA_real_, 3), rows)
  for (h in c(names(maps), "both")) {
    size <- counts[h, "a"] + counts[h, "b"]
    if (size > 0) {
      dice[[h]] <- 2 * counts[h, "both"] / size
      jaccard[[h]] <- counts[h, "both"] / (size - counts[h, "both"])
    }
  }
  if (length(maps) == 1L) {
    counts <- counts[c(names(maps), "both"), , drop = FALSE]
  }

  if (verbose) {
    lines <- c(
      "i" = paste0(
        "Cluster overlap between {.strong ",
        escape_cli(label_a),
        "} and {.strong ",
        escape_cli(label_b),
        "}"
      )
    )
    for (h in c(names(maps), if (length(maps) == 2L) "both")) {
      lines <- c(
        lines,
        "*" = paste0(
          "{.strong ",
          h,
          "}:",
          pad_filler(h, 5L),
          "Dice = {.valnum ",
          formatC(dice[[h]], digits = 3, format = "f"),
          "} (",
          counts[h, "both"],
          " shared of ",
          counts[h, "a"],
          " and ",
          counts[h, "b"],
          " vertices)"
        )
      )
    }
    print_lines(lines)
  }

  structure(dice, jaccard = jaccard, counts = counts)
}


#' @title Compare the fit of two models, vertex by vertex
#'
#' @description
#' Finds a model fit map (by default the AIC) of two models with
#' [get_maps()], takes their difference with [vw_diff()] and reports, per
#' hemisphere, how large it is and in how many vertices each model fits
#' better.
#'
#' @inheritParams get_maps
#' @param model The two models to compare, as in [get_maps()]. The
#'   difference is `model[1] - model[2]`.
#' @param map The fit map: `"aic"` (default), or any other fit map the two
#'   models share, e.g. `"r2m"` or `"r2c"`.
#' @param cutoffs Differences to count vertices beyond (see [vw_diff()]). By
#'   default `c(0, 2)` for the AIC (lower is better, and a difference of more
#'   than 2 is the usual rule of thumb for one that matters), `0` otherwise.
#' @param verbose Logical. Print the summary (default `TRUE`).
#'
#' @details
#' Comparing AIC values only makes sense for models fitted to the same
#' observations of the same measure, with the same likelihood. In
#' particular, the mixed models fit by REML by default (`REML = TRUE`), and
#' REML AICs cannot compare models with different fixed effects: refit both
#' with `REML = FALSE` for that. `compare_fit()` warns when the summary files
#' show either problem.
#'
#' @returns Invisibly, a `data.frame` with one row per hemisphere (`lh`,
#'   `rh`, and `both` when there are two) and cutoff: the number of vertices
#'   compared, the median and quartiles of the difference, and the percentage
#'   of vertices where `model[1]` is lower than `model[2]` by more than the
#'   cutoff (`pct_a_lower`) and higher by more than it (`pct_a_higher`).
#'
#' @seealso `vignette("10-model-fit-comparison")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' compare_fit("path/to/results", model = c("agesqr", "sexint"),
#'             measure = "area")
#'
#' @export
#'
compare_fit <- function(
  res_dir,
  model,
  measure,
  map = "aic",
  hemi = c("both", "lh", "rh"),
  cutoffs = NULL,
  verbose = TRUE
) {
  hemi <- match.arg(hemi)
  if (missing(measure)) {
    measure <- NULL
  }
  if (length(model) != 2L) {
    vw_error("{.arg model} must name exactly two models to compare.")
  }

  idx <- index_results(res_dir)
  maps <- find_maps(idx, res_dir, map, model, NULL, measure, hemi)
  if (length(maps) != 2L) {
    vw_error(
      "Found a {.val {map}} map for only {length(maps)} of the two models."
    )
  }

  if (map == "aic") {
    check_reml_comparison(idx, res_dir, model, measure)
  }

  cutoffs <- cutoffs %||% if (map == "aic") c(0, 2) else 0
  cutoffs <- sort(unique(c(0, abs(cutoffs))))

  d <- vw_diff(
    maps[[1]],
    maps[[2]],
    label_a = model[1],
    label_b = model[2],
    cutoffs = cutoffs,
    verbose = verbose
  )

  if (verbose && map == "aic") {
    vw_message(c(
      "i" = "Lower AIC is better: {.strong {model[1]} {\"<\"} {model[2]}} counts the
             vertices where {.val {model[1]}} fits better."
    ))
  }

  diffs <- list(lh = d$lh, rh = d$rh)
  diffs <- diffs[lengths(diffs) > 0L]
  if (length(diffs) == 2L) {
    diffs$both <- c(d$lh, d$rh)
  }

  rows <- lapply(names(diffs), \(h) {
    x <- diffs[[h]][is.finite(diffs[[h]])]
    q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
    data.frame(
      hemi = h,
      cutoff = cutoffs,
      n_vertices = length(x),
      median_diff = q[2],
      q1_diff = q[1],
      q3_diff = q[3],
      pct_a_lower = vapply(cutoffs, \(cc) 100 * mean(x < -cc), numeric(1)),
      pct_a_higher = vapply(cutoffs, \(cc) 100 * mean(x > cc), numeric(1))
    )
  })

  invisible(do.call(rbind, rows))
}


#' @title Test the difference between two terms of one model
#'
#' @description
#' Tests, at every vertex, whether two coefficients of the same model differ:
#' the estimate is \eqn{\beta_a - \beta_b} and its standard error
#' \eqn{\sqrt{SE_a^2 + SE_b^2 - 2\,\mathrm{cov}(\beta_a, \beta_b)}}. For
#' example, whether the effect of one exposure is larger than that of
#' another, or whether two levels of a factor differ (when neither is the
#' reference level).
#'
#' This needs the covariance between the two estimates, which the pipeline
#' saves when asked: run [run_vw_lm()] or [run_vw_lmm()] with
#' `save_cov = c("<term a>", "<term b>")`. It is written to
#' `<hemi>.<measure>.cov.mgh`, and the two terms are recorded in the model
#' summary. [run_vw_slowlmm()], [run_vw_fastlmm()] and the multi-site
#' pipelines do not save it.
#'
#' @inheritParams get_maps
#' @param model The model, as in [get_maps()]. Can be left out when
#'   `res_dir` holds a single model.
#' @param term The two terms, as in `stack_names.txt`. The estimate is
#'   `term[1] - term[2]`.
#' @param fdr Logical. Also return Benjamini-Hochberg q-values (default
#'   `TRUE`), over the cortex vertices of the template, as the pipelines do.
#' @param verbose Logical. Print a summary (default `TRUE`).
#'
#' @details
#' The p-values use the t distribution with the degrees of freedom the run
#' recorded (`residual_df`: with weights in [run_vw_fastlmm()], the number of
#' participants minus one), and the normal distribution when there are none
#' (runs made with `pvalue_method = "t-as-z"`, or summaries from before 1.4.0).
#' With multiple imputation, the covariance is pooled with Rubin's rules like
#' the standard errors, and the degrees of freedom are those of the complete
#' data.
#'
#' The result is corrected for multiple testing by FDR only. To run a
#' cluster-wise correction on it, or for a contrast of more than two terms,
#' reparameterise the model so that the contrast is a term of its own (e.g.
#' recode the factor so that one of the two levels is the reference).
#'
#' This compares two terms of **one fit**. It is not a test of the same term
#' in two models, or in two samples: see `vignette("08-inspect-results")`.
#'
#' @returns A list with elements `estimate`, `se`, `t`, `p` and (with
#'   `fdr = TRUE`) `q`, each a `list(lh = , rh = )` of vectors (`NULL` for a
#'   hemisphere not asked for). Write them to `.mgh` files with
#'   [write_mgh()] to plot them, or pass them to [plot_vw_surf()].
#'
#' @examplesIf dir.exists("path/to/results")
#' con <- vw_contrast("path/to/results", model = "agesqr",
#'                    term = c("age", "age2"), measure = "area")
#' plot_vw_surf(lh = con$t$lh, rh = con$t$rh)
#'
#' @export
#'
vw_contrast <- function(
  res_dir,
  model = NULL,
  term,
  measure,
  hemi = c("both", "lh", "rh"),
  fdr = TRUE,
  verbose = TRUE
) {
  hemi <- match.arg(hemi)
  hemis <- if (hemi == "both") c("lh", "rh") else hemi
  if (missing(measure)) {
    measure <- NULL
  }

  if (missing(term) || length(term) != 2L) {
    vw_error("{.arg term} must name exactly two terms of the model.")
  }
  if (length(model) > 1L) {
    vw_error("{.arg model} must name one model.")
  }

  idx <- index_results(res_dir)
  if (is.null(model)) {
    if (length(unique(idx$model)) > 1L) {
      vw_error(c(
        "{.path {res_dir}} holds several models: choose one with
         {.arg model}.",
        "i" = "Available: {.or {.val {unique(idx$model)}}}."
      ))
    }
    model <- idx$model[1]
  }

  coef <- find_maps(idx, res_dir, "coef", model, term, measure, hemi)
  if (length(coef) != 2L) {
    vw_error("Found the coefficients of only {length(coef)} of the two terms.")
  }
  se <- find_maps(idx, res_dir, "se", model, term, measure, hemi)

  out <- list(estimate = list(), se = list(), t = list(), p = list())
  if (fdr) {
    out$q <- list()
  }

  for (h in hemis) {
    y <- read_model_summary(idx, res_dir, model, measure, h)
    if (is.null(y)) {
      next
    }
    cov_path <- file.path(
      dirname(coef[[1]][[h]] %||% ""),
      paste(h, measure, "cov.mgh", sep = ".")
    )

    pipeline <- infer_pipeline(y)
    saved <- parse_cov_terms(y$covariance_between_terms, dirname(cov_path))
    if (!file.exists(cov_path) || !length(saved)) {
      vw_error(c(
        "No covariance between {.val {term[1]}} and {.val {term[2]}} was
         saved for {.val {model}} ({h}).",
        "i" = if (pipeline %in% c("run_vw_lm", "run_vw_lmm")) {
          "Re-run {.fn {pipeline}} with
           {.code save_cov = c(\"{term[1]}\", \"{term[2]}\")}."
        } else {
          "{.fn {pipeline}} does not save it: only {.fn run_vw_lm} and
           {.fn run_vw_lmm} do, with {.arg save_cov}."
        }
      ))
    }
    if (!setequal(saved, term)) {
      vw_error(c(
        "The covariance saved for {.val {model}} is between
         {.val {saved[1]}} and {.val {saved[2]}}, not {.val {term[1]}} and
         {.val {term[2]}}.",
        "i" = "Re-run with {.code save_cov = c(\"{term[1]}\", \"{term[2]}\")}."
      ))
    }

    ca <- load_mgh(coef[[1]][[h]])
    cb <- load_mgh(coef[[2]][[h]])
    sa <- load_mgh(se[[1]][[h]])
    sb <- load_mgh(se[[2]][[h]])
    cv <- load_mgh(cov_path)

    est <- ca - cb
    v <- sa^2 + sb^2 - 2 * cv
    s <- ifelse(is.finite(v) & v > 0, sqrt(v), NA_real_)
    tval <- est / s
    df <- contrast_df(y)
    p <- if (is.finite(df)) {
      2 * stats::pt(-abs(tval), df = df)
    } else {
      2 * stats::pnorm(-abs(tval))
    }

    out$estimate[[h]] <- est
    out$se[[h]] <- s
    out$t[[h]] <- tval
    out$p[[h]] <- p

    if (fdr) {
      # As the pipelines do (see `convert_to_mgh()`): over the cortex mask,
      # with untested vertices counted as p = 1
      n <- length(p)
      fdr_mask <- get_fdr_mask(h, detect_template(n), n)
      p1 <- ifelse(is.finite(p), p, 1)
      q <- rep(1, n)
      q[fdr_mask] <- stats::p.adjust(p1[fdr_mask], method = "BH")
      out$q[[h]] <- q
    }

    if (verbose) {
      ok <- is.finite(p)
      q_txt <- if (fdr) {
        paste0(", ", sum(out$q[[h]][ok] < 0.05), " with q < 0.05")
      } else {
        ""
      }
      print_lines(c(
        "i" = paste0(
          "{.strong ",
          escape_cli(term[1]),
          " \u2212 ",
          escape_cli(term[2]),
          "} in {.strong ",
          escape_cli(model),
          "}, ",
          h,
          " ",
          measure,
          if (is.finite(df)) paste0(" (t, ", df, " df)") else " (normal)"
        ),
        "*" = format_range_line(
          "estimate",
          compute_median_range(est, 4),
          pad = 9,
          note = "* median [range]"
        ),
        "*" = paste0(
          sum(ok),
          " vertices: ",
          sum(p[ok] < 0.05),
          " with p < 0.05",
          q_txt
        )
      ))
    }
  }

  if (!length(out$estimate)) {
    vw_error("No summary file found for {.val {model}} ({measure}).")
  }

  # Always both hemispheres, as `get_maps()` returns them
  lapply(out, \(x) list(lh = x$lh, rh = x$rh))
}


#' Subtract hemisphere maps safely
#'
#' Internal helper to subtract map `b` from `a` with sanity and length checks.
#'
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


#' @title Print difference map summary statistics
#' @noRd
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

  header <- paste(
    vapply(
      names(stat_vals),
      function(nm) paste0(pad_filler(nm, stat_length), nm),
      character(1)
    ),
    collapse = ''
  )

  values <- paste(
    vapply(
      names(stat_vals),
      function(nm) {
        plain <- cli::cli_format(cli_round(stat_vals[[nm]], digits))
        paste0(
          pad_filler(plain, stat_length),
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
#' @noRd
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


#' @title Resolve two maps and pair them by hemisphere
#'
#' @returns A list named by the hemispheres both maps have, each
#'   `list(a = , b = )` of numeric vectors of the same length.
#'
#' @noRd
pair_hemi_maps <- function(
  a,
  b,
  need_hemi = TRUE,
  call = rlang::caller_env()
) {
  default <- if (need_hemi) NULL else "lh"
  a <- resolve_hemi_maps(a, default_hemi = default, arg = "a", call = call)
  b <- resolve_hemi_maps(b, default_hemi = default, arg = "b", call = call)

  hemis <- c("lh", "rh")[
    !vapply(a, is.null, logical(1)) & !vapply(b, is.null, logical(1))
  ]
  if (!length(hemis)) {
    vw_error(
      "{.arg a} and {.arg b} have no hemisphere in common.",
      call = call
    )
  }

  out <- list()
  for (h in hemis) {
    if (length(a[[h]]) != length(b[[h]])) {
      vw_error(
        c(
          "The {h} maps have different lengths ({length(a[[h]])} vs
           {length(b[[h]])}).",
          "i" = "Both maps must be on the same surface template."
        ),
        call = call
      )
    }
    out[[h]] <- list(a = a[[h]], b = b[[h]])
  }
  out
}


#' @title The vertices a comparison is computed over
#' @noRd
analysis_mask <- function(hemi, n_verts, mask = "cortex") {
  if (mask == "none") {
    return(rep(TRUE, n_verts))
  }
  get_fdr_mask(hemi, detect_template(n_verts), n_verts)
}


#' @title Read the summary file of one model, measure and hemisphere
#' @param idx `index_results(res_dir)`.
#' @returns The parsed yml, or `NULL` when there is none.
#' @noRd
read_model_summary <- function(idx, res_dir, model, measure, hemi) {
  labels <- select_models(idx, model, res_dir)
  dirs <- unique(idx$dir[idx$model %in% labels$model])
  f <- file.path(dirs, paste(hemi, measure, "model.summary.yml", sep = "."))
  f <- f[file.exists(f)]
  if (length(f)) yaml::read_yaml(f[1]) else NULL
}


#' @title Warn when AIC values of two models cannot be compared
#'
#' @description
#' Checks the summary files of the two models: the number of observations
#' must match, and REML fits must have the same fixed effects (and no REML
#' fit can be compared with an ML one).
#'
#' @noRd
check_reml_comparison <- function(idx, res_dir, model, measure) {
  info <- lapply(model, \(m) {
    y <- NULL
    for (h in c("lh", "rh")) {
      y <- y %||% read_model_summary(idx, res_dir, m, measure, h)
    }
    if (is.null(y)) {
      return(NULL)
    }
    d <- unique(idx$dir[idx$model == select_models(idx, m, res_dir)$model])[1]
    stack_file <- file.path(d, "stack_names.txt")
    pipeline <- infer_pipeline(y)
    list(
      n_obs = y$n_observations_effective %||% y$n_observations,
      # Not recorded by every pipeline before 1.4.0: every mixed model
      # pipeline defaults to REML, the linear models and meta-analyses have
      # no restricted likelihood
      reml = y$REML %||% !pipeline %in% c("run_vw_lm", "run_vw_meta"),
      terms = if (file.exists(stack_file)) {
        read_stack_names(d)$stack_name
      } else {
        NULL
      }
    )
  })
  if (any(vapply(info, is.null, logical(1)))) {
    return(invisible(NULL))
  }

  n_obs <- list(info[[1]]$n_obs, info[[2]]$n_obs)
  # Summaries without the number of observations cannot be checked
  if (!any(vapply(n_obs, is.null, logical(1))) && n_obs[[1]] != n_obs[[2]]) {
    cli::cli_warn(c(
      "{.val {model[1]}} and {.val {model[2]}} were fitted to different
       numbers of observations ({info[[1]]$n_obs} and {info[[2]]$n_obs}).",
      "i" = "AIC values are only comparable on the same observations."
    ))
  }

  reml <- c(isTRUE(info[[1]]$reml), isTRUE(info[[2]]$reml))
  if (reml[1] != reml[2]) {
    cli::cli_warn(c(
      "One model was fitted by REML and the other by maximum likelihood.",
      "i" = "Their AIC values are not comparable: refit both with
             {.code REML = FALSE}."
    ))
  } else if (all(reml) && !setequal(info[[1]]$terms, info[[2]]$terms)) {
    cli::cli_warn(c(
      "{.val {model[1]}} and {.val {model[2]}} have different fixed effects
       but were fitted by REML.",
      "i" = "REML AIC values cannot compare fixed effects: refit both with
             {.code REML = FALSE}."
    ))
  }

  invisible(NULL)
}


#' @title The two terms whose covariance a run saved
#'
#' @description
#' Recorded as the two term names since 1.4.0. Earlier summaries record
#' their stack numbers pasted together (e.g. `"2and3"`), which are looked up
#' in `stack_names.txt`.
#'
#' @returns A character vector of two term names, or `character()` when no
#'   covariance was saved.
#'
#' @noRd
parse_cov_terms <- function(x, dir) {
  if (is.null(x) || !length(x) || identical(x, "")) {
    return(character())
  }
  x <- as.character(unlist(x))
  if (length(x) == 1L && grepl("^[0-9]+and[0-9]+$", x)) {
    k <- as.integer(strsplit(x, "and", fixed = TRUE)[[1]])
    stacks <- read_stack_names(dir)
    return(stacks$stack_name[k])
  }
  x
}


#' @title Degrees of freedom for a contrast
#' @noRd
contrast_df <- function(yml) {
  if (identical(yml$pvalue_method, "t-as-z")) {
    return(Inf)
  }
  as.numeric(yml$residual_df %||% Inf)
}
