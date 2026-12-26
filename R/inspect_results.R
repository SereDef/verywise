# =============================================================================
# Find and summarise results after a run: an index of every map in a project
# (one or more result folders), the paths of the maps asked for, and a console
# overview of each model read from its summary files.
#
# Exported:
#   get_maps()
#   summarize_results()
# Internal:
#   find_maps()
#   index_results()
#   index_model_dir()
#   cluster_map_alias()
#   read_result_summaries()
#   select_models()
#   pair_models_terms()
#   parse_summary_results()
#   coverage_percent()
#   infer_pipeline()
#   summary_tables()
#   rows_to_df()
#   print_model_overview()
# Constants:
#   CLUSTER_MAP_PATTERNS
# =============================================================================

# The cluster maps (`.sig.ocn.mgh`) carry the method, threshold and sign in
# their names; `get_maps()` also accepts these shorter names for them
CLUSTER_MAP_PATTERNS <- c(
  mcz.clusters = "^cache\\.th[0-9]+\\.[a-z]+\\.sig\\.ocn$",
  rft.clusters = "^grf\\.th[0-9]+\\.[a-z]+\\.sig\\.ocn$",
  tfce.clusters = "^tfce\\.sig\\.ocn$"
)


#' @title Find result maps across models
#'
#' @description
#' Returns the paths of one kind of map (e.g. the AIC, or the coefficients of
#' a term) for one or more models in a results folder, ready to be compared
#' with [vw_diff()], [vw_corr()] or [vw_overlap()], plotted with
#' [plot_vw_map()] or [plot_vw_surf()], or loaded with [load_mgh()].
#'
#' A "model" is a folder holding the output of one `run_*` call (its
#' `outp_dir`). `res_dir` can be one such folder or a project folder with
#' several, at any depth.
#'
#' @param res_dir Path to a results folder: one model's output directory, or a
#'   folder that contains several of them (in sub-folders).
#' @param map The map to find. For model fit maps, the suffix of the file:
#'   `"aic"`, `"r2"`, `"r2adj"`, `"sigma"` ([run_vw_lm()]); `"aic"`, `"r2c"`,
#'   `"r2m"`, `"icc1"`, ..., `"singular"` ([run_vw_lmm()],
#'   [run_vw_slowlmm()]); `"lambda"`, `"icc"`, `"r2c"`, `"r2m"`, `"aic"`
#'   ([run_vw_fastlmm()]). For per-term maps: `"coef"`, `"se"`, `"p"`, `"fdr"`,
#'   `"tfce.p"`, `"maxt.p"`, and the cluster maps, by their full suffix (e.g.
#'   `"cache.th30.abs.sig.ocn"`) or as `"mcz.clusters"`, `"rft.clusters"` or
#'   `"tfce.clusters"`. An unknown name is an error that lists the maps
#'   available.
#' @param model Model folder(s), as paths relative to `res_dir` (e.g.
#'   `"main/agesqr"`) or, when unique, by folder name (`"agesqr"`). `NULL`
#'   (default) means every model that has the map.
#' @param term Model term(s), as in `stack_names.txt`, for the per-term maps.
#'   `NULL` (default) means every term. Ignored for model fit maps.
#' @param measure The brain measure (e.g. `"thickness"`, `"area"`), one value.
#' @param hemi `"both"` (default), `"lh"` or `"rh"`.
#'
#' @details
#' `model` and `term` are paired element by element, and a single value is
#' recycled:
#' * `term = "age", model = c("m1", "m2")`: `age` in both models;
#' * `term = c("age", "sex"), model = "m1"`: both terms of `m1`;
#' * `term = c("age", "age2"), model = c("m1", "m2")`: `age` in `m1` and
#'   `age2` in `m2`.
#'
#' For every combination, use [expand.grid()] first. Combinations without a
#' file are left out, with one message. A term is found by its name, so it
#' does not matter that it is stored under a different stack number in each
#' model.
#'
#' @returns A named list, one element per map found, each a list with elements
#'   `lh` and `rh` holding the file paths (`NULL` for a hemisphere that was not
#'   asked for or is missing). Model fit maps are named after the model
#'   (`"m1"`), per-term maps after the model and term (`"m1/age"`).
#'
#' @seealso [summarize_results()] for an overview of what a folder contains,
#'   and `vignette("08-inspect-results")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' res_dir <- "path/to/results"
#' aic <- get_maps(res_dir, "aic", model = c("agesqr", "sexint"),
#'                 measure = "area")
#' b <- get_maps(res_dir, "coef", term = "age", model = c("agesqr", "sexint"),
#'               measure = "area")
#' load_mgh(aic$agesqr$lh)
#'
#' @export
#'
get_maps <- function(
  res_dir,
  map,
  model = NULL,
  term = NULL,
  measure,
  hemi = c("both", "lh", "rh")
) {
  hemi <- match.arg(hemi)
  if (!is.character(map) || length(map) != 1L) {
    vw_error("{.arg map} must be a single map name, e.g. {.val aic}.")
  }
  if (missing(measure)) {
    measure <- NULL
  }

  find_maps(index_results(res_dir), res_dir, map, model, term, measure, hemi)
}


#' @title The paths `get_maps()` returns, from an index of the folder
#'
#' @description
#' The work of [get_maps()] once the folder is indexed, so that the functions
#' that look up several kinds of maps walk the folder only once.
#'
#' @param idx `index_results(res_dir)`.
#' @inheritParams get_maps
#'
#' @noRd
find_maps <- function(
  idx,
  res_dir,
  map,
  model,
  term,
  measure,
  hemi,
  call = rlang::caller_env()
) {
  if (length(measure) != 1L) {
    vw_error(
      c(
        "Choose one {.arg measure}.",
        "i" = "Available: {.or {.val {unique(idx$measure)}}}."
      ),
      call = call
    )
  }

  hemis <- if (hemi == "both") c("lh", "rh") else hemi
  labels <- select_models(idx, model, res_dir, call = call)

  if (!measure %in% idx$measure) {
    vw_error(
      c(
        "No results for measure {.val {measure}} in {.path {res_dir}}.",
        "i" = "Available: {.or {.val {unique(idx$measure)}}}."
      ),
      call = call
    )
  }
  idx <- idx[idx$measure == measure, , drop = FALSE]

  is_map <- idx$map == map | idx$alias %in% map
  if (!any(is_map)) {
    available <- sort(unique(c(idx$map, stats::na.omit(idx$alias))))
    vw_error(
      c(
        "No {.val {map}} maps for measure {.val {measure}}.",
        "i" = "Available maps: {.val {available}}."
      ),
      call = call
    )
  }
  idx <- idx[is_map, , drop = FALSE]

  # A cluster map can exist at several thresholds; the short name then cannot
  # say which one is meant
  n_versions <- tapply(idx$map, paste(idx$model, idx$term), \(m) {
    length(unique(m))
  })
  if (any(n_versions > 1L)) {
    vw_error(
      c(
        "{.val {map}} matches more than one map: {.val {unique(idx$map)}}.",
        "i" = "Ask for one of them by its full name."
      ),
      call = call
    )
  }

  per_term <- any(!is.na(idx$term))
  idx$label <- labels$label[match(idx$model, labels$model)]
  idx <- idx[!is.na(idx$label), , drop = FALSE]

  pairs <- if (per_term) {
    pair_models_terms(
      idx,
      labels,
      term,
      model_given = !is.null(model),
      call = call
    )
  } else {
    data.frame(label = labels$label, term = NA_character_)
  }

  out <- list()
  missing_pairs <- character()

  for (i in seq_len(nrow(pairs))) {
    lab <- pairs$label[i]
    trm <- pairs$term[i]
    rows <- idx[
      idx$label == lab & (is.na(trm) | idx$term %in% trm),
      ,
      drop = FALSE
    ]
    name <- if (is.na(trm)) lab else paste0(lab, "/", trm)

    paths <- list(lh = NULL, rh = NULL)
    for (h in hemis) {
      p <- rows$path[rows$hemi == h]
      if (length(p)) paths[[h]] <- p[1]
    }

    if (is.null(paths$lh) && is.null(paths$rh)) {
      missing_pairs <- c(missing_pairs, name)
    } else {
      out[[name]] <- paths
    }
  }

  if (length(missing_pairs)) {
    vw_message(c(
      "i" = "No {.val {map}} map for {.val {missing_pairs}}; left out."
    ))
  }

  out
}


#' @title Overview of the results in a folder
#'
#' @description
#' Prints, for each model in a results folder, what was fitted and what came
#' out of it: the formula and the pipeline that ran it, the number of
#' observations and vertices, the corrections applied, the clusters each
#' correction found per term (with the share of the surface they cover), and
#' the model fit. Everything is read from the `.model.summary.yml` (or
#' `.meta.summary.yml`) files the pipelines write, so it is fast, and the
#' lines are the same as those the pipeline printed at the end of the run.
#'
#' @inheritParams get_maps
#' @param model Model folder(s) to show, as in [get_maps()]. `NULL` (default)
#'   shows every model.
#' @param measure Brain measure(s) to show. `NULL` (default) shows them all.
#' @param verbose Logical. Print the overview (default `TRUE`).
#'
#' @details
#' The coverage of a term's clusters is the number of vertices in its
#' clusters as a percentage of all the vertices of the surface template
#' (`n_vertices`), the same as the results wizard shows.
#'
#' Summaries written by earlier versions of `verywise` are read too: their
#' cluster results are reported under the method that produced them (`mcz`
#' for 1.3.8 and older).
#'
#' @returns Invisibly, a list of three `data.frame`s:
#' * `models`: one row per model, measure and hemisphere, with the pipeline,
#'   formula, number of observations and of vertices (all and analysed), and
#'   the corrections applied;
#' * `clusters`: one row per cluster (model, measure, hemi, term, method, and
#'   the cluster's id, size, area, p-value, peak vertex and region, and the
#'   range of the coefficients in it), plus, for TFCE, the number of its
#'   vertices that also pass the maxT correction;
#' * `fit`: one row per model fit statistic (model, measure, hemi, statistic,
#'   min, median, max).
#'
#' @seealso [get_maps()], and `vignette("08-inspect-results")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' smry <- summarize_results("path/to/results")
#' summarize_results("path/to/results", model = c("agesqr", "sexint"),
#'                   measure = "thickness")
#' smry$clusters
#'
#' @export
#'
summarize_results <- function(
  res_dir,
  model = NULL,
  measure = NULL,
  hemi = c("both", "lh", "rh"),
  verbose = TRUE
) {
  hemi <- match.arg(hemi)
  hemis <- if (hemi == "both") c("lh", "rh") else hemi

  smry <- read_result_summaries(res_dir)

  if (!nrow(smry)) {
    vw_message(
      c("!" = "No result summaries found in {.path {res_dir}}."),
      verbose = verbose
    )
    return(invisible(NULL))
  }

  labels <- select_models(smry, model, res_dir)
  smry$label <- labels$label[match(smry$model, labels$model)]
  smry <- smry[!is.na(smry$label) & smry$hemi %in% hemis, , drop = FALSE]

  if (!is.null(measure)) {
    unknown <- setdiff(measure, smry$measure)
    if (length(unknown)) {
      vw_error(c(
        "No results for measure{?s} {.val {unknown}}.",
        "i" = "Available: {.or {.val {unique(smry$measure)}}}."
      ))
    }
    smry <- smry[smry$measure %in% measure, , drop = FALSE]
  }

  # In the order asked for, then by measure and hemisphere
  smry <- smry[
    order(match(smry$label, labels$label), smry$measure, smry$hemi),
    ,
    drop = FALSE
  ]

  if (verbose) {
    vw_message(c("i" = "Results in:", " " = "{.path {res_dir}}"))
    for (lab in unique(smry$label)) {
      print_model_overview(smry[smry$label == lab, , drop = FALSE])
    }
  }

  invisible(summary_tables(smry))
}


#' @title Index every map in a results folder
#'
#' @description
#' One walk of the folder. Model folders are the folders that hold `.mgh`
#' maps or summary files; within each, the measures are taken from the summary
#' file names (`<hemi>.<measure>.model.summary.yml`, which is what makes
#' measures with dots in their name, like `w_g.pct`, unambiguous), or from the
#' coefficient maps when there is no summary. The terms come from
#' `stack_names.txt`; meta-analyses name their single term in the file names
#' instead (`<hemi>.<measure>.<term>.*`).
#'
#' @param res_dir A results folder.
#'
#' @returns A `data.frame` with one row per `.mgh` file: `model` (the folder
#'   relative to `res_dir`, or the name of `res_dir` itself), `dir`, `hemi`,
#'   `measure`, `stack`, `term`, `map` (the file suffix), `alias` (the short
#'   name of a cluster map, or `NA`) and `path`.
#'
#' @noRd
index_results <- function(res_dir, call = rlang::caller_env()) {
  if (!dir.exists(res_dir)) {
    vw_error("Results folder does not exist: {.path {res_dir}}.", call = call)
  }

  files <- list.files(
    res_dir,
    pattern = "^[lr]h\\..+(\\.mgh|\\.summary\\.yml)$",
    recursive = TRUE
  )
  dirs <- unique(dirname(files))

  idx <- do.call(
    rbind,
    lapply(dirs, \(d) {
      index_model_dir(res_dir, d, basename(files[dirname(files) == d]))
    })
  )

  if (is.null(idx) || !nrow(idx)) {
    vw_error(
      c(
        "No {.pkg verywise} result maps found in {.path {res_dir}}.",
        "i" = "Is this the {.arg outp_dir} of a {.pkg verywise} run?"
      ),
      call = call
    )
  }

  idx
}


#' @noRd
index_model_dir <- function(res_dir, d, files) {
  dir_path <- if (d == ".") res_dir else file.path(res_dir, d)
  model <- if (d == ".") basename(normalizePath(res_dir)) else d

  # The prefixes a map name can start with: <hemi>.<measure>[.<term>]
  ymls <- grep("\\.(model|meta)\\.summary\\.yml$", files, value = TRUE)
  prefixes <- data.frame(
    prefix = character(),
    hemi = character(),
    measure = character(),
    term = character()
  )

  for (y in ymls) {
    hemi <- substr(y, 1, 2)
    stem <- sub("^[lr]h\\.(.+)\\.(model|meta)\\.summary\\.yml$", "\\1", y)
    term <- NA_character_
    measure <- stem
    if (grepl("\\.meta\\.summary\\.yml$", y)) {
      res <- yaml::read_yaml(file.path(dir_path, y))$results
      term <- names(res)[1] %||% NA_character_
      if (!is.na(term) && endsWith(stem, paste0(".", term))) {
        measure <- substr(stem, 1, nchar(stem) - nchar(term) - 1L)
      }
    }
    prefixes[nrow(prefixes) + 1L, ] <- list(
      paste(hemi, stem, sep = "."),
      hemi,
      measure,
      term
    )
  }

  mghs <- grep("\\.mgh$", files, value = TRUE)

  # Measures without a summary (e.g. a run that did not finish, or files
  # moved by hand): what precedes `.stack<k>.coef.mgh`
  coef <- grep("\\.stack[0-9]+\\.coef\\.mgh$", mghs, value = TRUE)
  stems <- unique(sub("\\.stack[0-9]+\\.coef\\.mgh$", "", coef))
  stems <- setdiff(stems, prefixes$prefix)
  if (length(stems)) {
    for (s in stems) {
      prefixes[nrow(prefixes) + 1L, ] <- list(
        s,
        substr(s, 1, 2),
        substring(s, 4),
        NA_character_
      )
    }
  }

  if (!nrow(prefixes) || !length(mghs)) {
    return(NULL)
  }

  # Longest prefix first, so `lh.w_g.pct` wins over a measure called `w_g`
  prefixes <- prefixes[order(-nchar(prefixes$prefix)), , drop = FALSE]

  stack_file <- file.path(dir_path, "stack_names.txt")
  stacks <- if (file.exists(stack_file)) read_stack_names(dir_path) else NULL

  # Which prefix each file starts with (longest first), then the rest of its
  # name, vectorised over the files
  hit <- rep(NA_integer_, length(mghs))
  for (k in seq_len(nrow(prefixes))) {
    todo <- is.na(hit) & startsWith(mghs, paste0(prefixes$prefix[k], "."))
    hit[todo] <- k
  }
  keep <- !is.na(hit)
  if (!any(keep)) {
    return(NULL)
  }
  mghs <- mghs[keep]
  p <- prefixes[hit[keep], , drop = FALSE]
  rest <- sub("\\.mgh$", "", substring(mghs, nchar(p$prefix) + 2L))

  is_stack <- grepl("^stack[0-9]+\\.", rest)
  stack <- ifelse(
    is_stack,
    suppressWarnings(as.integer(sub("^stack([0-9]+)\\..*$", "\\1", rest))),
    NA_integer_
  )
  term <- if (is.null(stacks)) {
    rep(NA_character_, length(rest))
  } else {
    stacks$stack_name[match(stack, stacks$stack_number)]
  }
  # Meta-analyses name their term in the prefix
  term <- ifelse(is.na(p$term), term, p$term)
  map <- ifelse(is_stack, sub("^stack[0-9]+\\.", "", rest), rest)

  data.frame(
    model = model,
    dir = dir_path,
    hemi = p$hemi,
    measure = p$measure,
    stack = stack,
    term = term,
    map = map,
    alias = cluster_map_alias(map),
    path = file.path(dir_path, mghs),
    row.names = NULL
  )
}


#' @noRd
cluster_map_alias <- function(map) {
  alias <- rep(NA_character_, length(map))
  for (a in names(CLUSTER_MAP_PATTERNS)) {
    alias[grepl(CLUSTER_MAP_PATTERNS[[a]], map)] <- a
  }
  alias
}


#' @title Read every summary file in a results folder
#'
#' @returns A `data.frame` with one row per summary file: `model`, `hemi`,
#'   `measure`, `kind` (`"model"` or `"meta"`), `path`, and the parsed yml in
#'   the list column `yml`.
#'
#' @noRd
read_result_summaries <- function(res_dir, call = rlang::caller_env()) {
  if (!dir.exists(res_dir)) {
    vw_error("Results folder does not exist: {.path {res_dir}}.", call = call)
  }

  files <- list.files(
    res_dir,
    pattern = "^[lr]h\\..+\\.(model|meta)\\.summary\\.yml$",
    recursive = TRUE
  )

  out <- data.frame(
    model = character(),
    hemi = character(),
    measure = character(),
    kind = character(),
    path = character()
  )
  ymls <- list()

  for (f in files) {
    d <- dirname(f)
    y <- yaml::read_yaml(file.path(res_dir, f))
    b <- basename(f)
    kind <- sub("^.*\\.(model|meta)\\.summary\\.yml$", "\\1", b)
    measure <- sub("^[lr]h\\.(.+)\\.(model|meta)\\.summary\\.yml$", "\\1", b)
    if (kind == "meta") {
      term <- names(y$results)[1]
      if (!is.null(term) && endsWith(measure, paste0(".", term))) {
        measure <- substr(measure, 1, nchar(measure) - nchar(term) - 1L)
      }
    }
    out[nrow(out) + 1L, ] <- list(
      if (d == ".") basename(normalizePath(res_dir)) else d,
      substr(b, 1, 2),
      measure,
      kind,
      file.path(res_dir, f)
    )
    ymls[[length(ymls) + 1L]] <- y
  }

  out$yml <- ymls
  out
}


#' @title Match the models a user asked for
#'
#' @description
#' Models are named by their folder relative to the results folder; a model
#' can also be asked for by the last part of that path when it is unique.
#'
#' @param tab A `data.frame` with a `model` column.
#' @param model The user's `model` argument.
#'
#' @returns A `data.frame` with columns `model` (the full name) and `label`
#'   (the name the user gave, or the full name when `model = NULL`), in the
#'   order asked for.
#'
#' @noRd
select_models <- function(tab, model, res_dir, call = rlang::caller_env()) {
  available <- unique(tab$model)

  if (is.null(model)) {
    return(data.frame(model = available, label = available))
  }

  full <- vapply(
    model,
    \(m) {
      if (m %in% available) {
        return(m)
      }
      hit <- available[basename(available) == m]
      if (length(hit) == 1L) {
        return(hit)
      }
      if (length(hit) > 1L) {
        vw_error(
          c(
            "Model {.val {m}} is ambiguous: {.val {hit}}.",
            "i" = "Give its path relative to {.path {res_dir}}."
          ),
          call = call
        )
      }
      vw_error(
        c(
          "No model {.val {m}} in {.path {res_dir}}.",
          "i" = "Available: {.or {.val {available}}}."
        ),
        call = call
      )
    },
    character(1)
  )

  data.frame(model = unname(full), label = model)
}


#' @title Pair the models and terms asked for
#' @noRd
pair_models_terms <- function(
  idx,
  labels,
  term,
  model_given,
  call = rlang::caller_env()
) {
  if (is.null(term)) {
    # Every term of every model asked for
    terms <- lapply(labels$label, \(l) {
      unique(idx$term[idx$label == l & !is.na(idx$term)])
    })
    return(data.frame(
      label = rep(labels$label, lengths(terms)),
      term = unlist(terms)
    ))
  }

  # No model asked for: every model that has the terms
  if (!model_given) {
    has <- unique(idx[idx$term %in% term, c("label", "term")])
    has <- has[order(match(has$label, labels$label), match(has$term, term)), ]
    if (!nrow(has)) {
      vw_error(
        c(
          "No model has term{?s} {.val {term}}.",
          "i" = "Available terms: {.or {.val {unique(stats::na.omit(idx$term))}}}."
        ),
        call = call
      )
    }
    return(data.frame(label = has$label, term = has$term))
  }

  n_m <- nrow(labels)
  n_t <- length(term)
  if (n_m != n_t && n_m != 1L && n_t != 1L) {
    vw_error(
      c(
        "{.arg model} ({n_m}) and {.arg term} ({n_t}) must have the same
         length, or one of them length 1.",
        "i" = "They are paired element by element. For every combination, use
               {.code expand.grid(model = ..., term = ...)} and pass its
               columns."
      ),
      call = call
    )
  }
  n <- max(n_m, n_t)
  data.frame(
    label = rep_len(labels$label, n),
    term = rep_len(term, n)
  )
}


#' @title The per-term results of a summary file, whatever its layout
#'
#' @description
#' Since 1.4.0 the `results` field has one entry per term, with
#' `coef_summary` and, for each cluster-forming correction that ran on it,
#' `n_<method>_clusters` and `<method>_cluster_summary`. Earlier layouts are
#' converted to it:
#' * `results > <method> > <term>` (1.3.9 to 1.3.10, and the TFCE clusters
#'   of 1.4.0 development versions in `tfce_results > <term>`);
#' * `results > <term>` with `n_clusters` (1.3.8 and older, Monte Carlo
#'   simulations only).
#'
#' @param yml A parsed summary file.
#'
#' @returns The per-term list.
#'
#' @noRd
parse_summary_results <- function(yml) {
  res <- yml$results %||% list()
  methods <- c("mcz", "rft", "tfce")

  by_method <- length(res) && all(names(res) %in% methods)
  old_tfce <- yml$tfce_results

  if (by_method || !is.null(old_tfce)) {
    sources <- if (by_method) res else list()
    if (!is.null(old_tfce)) {
      sources$tfce <- old_tfce
    }
    out <- if (by_method) list() else res
    for (m in names(sources)) {
      for (term in names(sources[[m]])) {
        r <- sources[[m]][[term]]
        out[[term]]$coef_summary <- out[[term]]$coef_summary %||%
          r$coef_summary
        out[[term]][[paste0("n_", m, "_clusters")]] <- r$n_clusters
        out[[term]][[paste0(m, "_cluster_summary")]] <- r$cluster_summary
      }
    }
    return(out)
  }

  lapply(res, \(r) {
    if (is.null(r$n_clusters)) {
      return(r)
    }
    list(
      coef_summary = r$coef_summary,
      n_mcz_clusters = r$n_clusters,
      mcz_cluster_summary = r$cluster_summary
    )
  })
}


#' @noRd
coverage_percent <- function(cluster_summary, n_vertices) {
  if (is.null(n_vertices) || !length(cluster_summary)) {
    return(0)
  }
  sizes <- vapply(
    cluster_summary,
    \(cl) as.numeric(cl$cluster_size %||% 0),
    numeric(1)
  )
  100 * sum(sizes) / n_vertices
}


#' @title Which pipeline wrote a summary file
#'
#' @description
#' Recorded as `pipeline` since 1.4.0; for older files it is told apart from
#' the fields each pipeline writes.
#'
#' @noRd
infer_pipeline <- function(yml, kind = "model") {
  if (!is.null(yml$pipeline)) {
    return(yml$pipeline)
  }
  if (kind == "meta") {
    return("run_vw_meta")
  }
  switch(
    yml$model_type %||% "",
    "linear model" = "run_vw_lm",
    "linear mixed model (closed form)" = "run_vw_fastlmm",
    "distributed linear mixed model" = "run_vw_fed_aggr",
    if (!is.null(yml$n_voxels)) {
      "run_voxw_lmm"
    } else if (!is.null(yml$model_fit[["Singular fits"]])) {
      "run_vw_lmm / run_vw_slowlmm"
    } else {
      "unknown"
    }
  )
}


#' @title The summary files as the tables `summarize_results()` returns
#' @noRd
summary_tables <- function(smry) {
  models <- list()
  clusters <- list()
  fit <- list()

  val <- function(x, na = NA) if (is.null(x)) na else x

  for (i in seq_len(nrow(smry))) {
    y <- smry$yml[[i]]
    key <- list(
      model = smry$label[i],
      measure = smry$measure[i],
      hemi = smry$hemi[i]
    )

    models[[i]] <- c(
      key,
      list(
        pipeline = infer_pipeline(y, smry$kind[i]),
        formula = gsub("\\s+", " ", paste(val(y$model), collapse = " ")),
        n_observations = val(
          y$n_observations_effective %||% y$n_observations,
          NA_integer_
        ),
        n_studies = val(y$n_studies, NA_integer_),
        n_vertices = val(y$n_vertices %||% y$n_voxels, NA_integer_),
        n_vertices_effective = val(
          y$n_vertices_effective %||% y$n_voxels_effective,
          NA_integer_
        ),
        corrections = paste(y$multiple_testing_correction, collapse = ", "),
        path = smry$path[i]
      )
    )

    res <- parse_summary_results(y)
    for (term in names(res)) {
      for (m in c("mcz", "rft", "tfce")) {
        for (cl in res[[term]][[paste0(m, "_cluster_summary")]]) {
          clusters[[length(clusters) + 1L]] <- c(
            key,
            list(
              term = term,
              method = m,
              cluster_id = val(cl$cluster_id, NA_integer_),
              size = val(cl$cluster_size, NA_integer_),
              area = val(cl$cluster_area, NA_real_),
              p = val(cl$cluster_p, NA_real_),
              peak_id = val(cl$peak_id, NA_integer_),
              peak_ROI = val(cl$peak_ROI, NA_character_),
              n_maxt_sig = val(cl$n_maxt_sig, NA_integer_),
              min_coef = val(cl$min_coef, NA_real_),
              median_coef = val(cl$median_coef, NA_real_),
              max_coef = val(cl$max_coef, NA_real_)
            )
          )
        }
      }
    }

    mf <- y$model_fit
    for (nm in names(mf)) {
      v <- mf[[nm]]
      if (nm == "ICC" && is.list(v) && is.null(v$median)) {
        stats <- stats::setNames(v, paste("ICC", names(v)))
      } else if (is.list(v) && !is.null(v$median)) {
        stats <- stats::setNames(list(v), nm)
      } else {
        next
      }
      for (st in names(stats)) {
        q <- stats[[st]]
        fit[[length(fit) + 1L]] <- c(
          key,
          list(
            statistic = st,
            min = as.numeric(val(q$min)),
            median = as.numeric(val(q$median)),
            max = as.numeric(val(q$max))
          )
        )
      }
    }
  }

  list(
    models = rows_to_df(models),
    clusters = rows_to_df(clusters),
    fit = rows_to_df(fit)
  )
}


#' @title Bind a list of rows (named lists of scalars) into a data.frame
#' @noRd
rows_to_df <- function(rows) {
  if (!length(rows)) {
    return(data.frame())
  }
  cols <- names(rows[[1]])
  out <- lapply(cols, \(cl) unlist(lapply(rows, `[[`, cl), use.names = FALSE))
  names(out) <- cols
  as.data.frame(out, stringsAsFactors = FALSE)
}


#' @title Print the overview of one model
#'
#' @description
#' Built from the same line formatters the pipelines print with (see
#' `format_range_line()`), and printed one block at a time with
#' `print_lines()`, which keeps a large project fast to summarise.
#'
#' @param smry The rows of `read_result_summaries()` for one model.
#'
#' @noRd
print_model_overview <- function(smry) {
  first <- smry$yml[[1]]

  cli::cli_text("")
  cli::cli_rule(
    left = escape_cli(smry$label[1]),
    right = infer_pipeline(first, smry$kind[1])
  )

  head <- character()
  formula <- gsub("\\s+", " ", paste(first$model %||% "", collapse = " "))
  if (nzchar(formula)) {
    head <- c(" " = paste0("{.code ", escape_cli(formula), "}"))
  }
  n_obs <- first$n_observations_effective %||% first$n_observations
  scale <- c(
    if (!is.null(first$n_studies)) paste(first$n_studies, "studies"),
    if (!is.null(n_obs)) paste(n_obs, "observations"),
    if (!is.null(first$n_sites)) paste(first$n_sites, "sites"),
    if ((first$n_datasets %||% 1) > 1) {
      paste(first$n_datasets, "imputed datasets")
    }
  )
  if (length(scale)) {
    head <- c(head, " " = paste(scale, collapse = " \u00b7 "))
  }
  print_lines(head)

  for (i in seq_len(nrow(smry))) {
    y <- smry$yml[[i]]
    res <- parse_summary_results(y)
    n_vertices <- y$n_vertices %||% y$n_voxels
    n_eff <- y$n_vertices_effective %||% y$n_voxels_effective
    low_res <- is.null(y$n_voxels) &&
      !is.null(n_vertices) &&
      n_vertices < count_vertices("fsaverage")

    methods <- c("mcz", "rft", "tfce")
    has_method <- vapply(
      methods,
      \(m) {
        any(vapply(
          res,
          \(r) !is.null(r[[paste0("n_", m, "_clusters")]]),
          logical(1)
        ))
      },
      logical(1)
    )
    # Summaries older than 1.3.9 do not list the corrections applied
    mtc <- y$multiple_testing_correction %||% methods[has_method]

    lines <- c(
      "",
      " " = paste0(
        "{.strong ",
        escape_cli(smry$measure[i]),
        " ",
        smry$hemi[i],
        "}: ",
        n_eff %||% "?",
        " of ",
        n_vertices %||% "?",
        " vertices analysed",
        if (low_res) " (low-resolution template)" else "",
        " \u00b7 correction: ",
        if (length(mtc)) paste(mtc, collapse = ", ") else "none"
      )
    )

    terms <- names(res)
    pad <- max(nchar(terms), 1L) + 1L

    for (m in methods[has_method]) {
      key <- paste0("n_", m, "_clusters")
      has <- terms[vapply(res, \(r) !is.null(r[[key]]), logical(1))]
      # The note goes on the first line that shows a range
      first_hit <- which(vapply(has, \(t) res[[t]][[key]] > 0, logical(1)))[1]
      cl_lines <- vapply(
        seq_along(has),
        \(j) {
          r <- res[[has[j]]]
          format_cluster_line(
            has[j],
            n_clusters = r[[key]],
            q = r$coef_summary,
            coverage = coverage_percent(
              r[[paste0(m, "_cluster_summary")]],
              n_vertices
            ),
            pad = pad,
            note = if (isTRUE(j == first_hit)) "* median coef [range]" else ""
          )
        },
        character(1)
      )
      lines <- c(
        lines,
        "i" = paste(toupper(m), "clusters"),
        stats::setNames(cl_lines, rep("*", length(cl_lines)))
      )
    }

    if (length(y$model_fit)) {
      lines <- c(
        lines,
        "i" = "Model fit",
        format_fit_summary(y$model_fit, n_fitted = n_eff)
      )
    }

    print_lines(lines)
  }

  invisible(NULL)
}
