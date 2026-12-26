# =============================================================================
# Follow-up analyses after a run: the observations' own values in each
# significant cluster, and a .gitignore that shares the group-level results
# of a project without its individual-level data.
#
# Exported:
#   extract_cluster_values()
#   generate_gitignore()
# Internal:
#   check_gitignore_choice()
#   gitignore_rules()
#   glob_to_regex()
#   escape_gitignore()
#   shareable_tarballs()
#   find_git_root()
#   relative_path()
#   report_gitignore()
# Constants:
#   GITIGNORE_FIT_MAPS
#   GITIGNORE_OTHER_MAPS
# =============================================================================

#' @title
#' Extract each observation's average value in every significant cluster
#'
#' @description
#' For follow-up analyses of the significant clusters of one term: for every
#' observation (every row of the super-subject matrix, i.e. every participant
#' and time point), the mean (or median) of the brain measure over the
#' vertices of each cluster. These are the observations' own data, not model
#' estimates, so they can go into any further model, plot or table.
#'
#' @param ss_dir Directory containing the super-subject matrix (the
#'   `save_ss` folder of the run).
#' @param res_dir Directory containing the results of the run (its
#'   `outp_dir`), with `stack_names.txt` and the cluster maps.
#' @param term The model term whose clusters are used, as in
#'   `stack_names.txt`.
#' @param measure The brain measure (e.g. `"thickness"`, `"area"`).
#' @param hemi The hemisphere: `"lh"` or `"rh"`.
#' @param mtc Which multiple testing correction produced the clusters: `"mcz"`
#'   (Monte Carlo simulation, default), `"rft"` (random field theory) or
#'   `"tfce"`.
#' @param mcz_thr The cluster-forming threshold used in the analysis (ignored
#'   for `"tfce"`). Default: `30`.
#' @param fun How to summarise the vertices of a cluster: `"mean"` (default)
#'   or `"median"`.
#'
#' @return A data frame with one row per observation: `folder_id`, then one
#'   column per cluster, named
#'   `<fun>_<hemi>_<measure>_<stack>_cluster<k>`. `NULL` (with a message) when
#'   the term has no significant cluster.
#'
#' @examplesIf dir.exists("path/to/ss_dir")
#' vals <- extract_cluster_values(
#'   ss_dir = "path/to/ss_dir",
#'   res_dir = "path/to/res_dir",
#'   term = "age",
#'   measure = "thickness",
#'   hemi = "lh"
#' )
#'
#' @export
#'
extract_cluster_values <- function(
  ss_dir,
  res_dir,
  term,
  measure,
  hemi,
  mtc = c("mcz", "rft", "tfce"),
  mcz_thr = 30,
  fun = c("mean", "median")
) {
  # Match mesh arguments
  hemi <- match.arg(hemi, c("lh", "rh"))
  fun <- match.arg(fun)
  mtc <- match.arg(mtc)

  # Validate paths
  if (!dir.exists(res_dir)) {
    vw_error("Results directory does not exist: {.path {res_dir}}")
  }
  if (!dir.exists(ss_dir)) {
    vw_error("Super-subject directory does not exist: {.path {ss_dir}}")
  }

  # Find term stack index
  stack <- find_stack(res_dir, term)

  # Cluster map written by the requested correction. The sign of the test is
  # not fixed (it is "abs" by default), so it is matched rather than assumed
  map_prefix <- paste(hemi, measure, stack, sep = ".")
  map_pattern <- if (mtc == "tfce") {
    paste0("^", map_prefix, "\\.tfce\\.sig\\.ocn\\.mgh$")
  } else {
    paste0(
      "^",
      map_prefix,
      "\\.",
      MTC_FILE_INFIX[[mtc]],
      "\\.th",
      mcz_thr,
      "\\.[a-z]+\\.sig\\.ocn\\.mgh$"
    )
  }
  ocn_map_file <- list.files(res_dir, pattern = map_pattern, full.names = TRUE)

  if (length(ocn_map_file) != 1L) {
    vw_error(c(
      "Could not find a unique {.val {mtc}} cluster map for term
                {.val {term}} in {.path {res_dir}}.",
      "i" = "Looked for files matching {.code {map_pattern}}
                      ({length(ocn_map_file)} found)."
    ))
  }

  clusters <- load_mgh(ocn_map_file)

  if (max(clusters) == 0) {
    vw_message(c("i" = "No significant clusters found."))
    return(NULL)
  }

  vw_message(table(clusters), type = 'table')

  # The super-subject matrix can be stored at any template resolution
  ss_file <- list.files(
    ss_dir,
    full.names = TRUE,
    pattern = paste0(
      "^",
      hemi,
      "\\.",
      measure,
      "\\.fsaverage\\d*\\.supersubject\\.rds$"
    )
  )
  if (length(ss_file) != 1L) {
    vw_error(
      "Could not find a unique {hemi} {measure} super-subject file in
              {.path {ss_dir}} ({length(ss_file)} found)."
    )
  }
  ss <- bigstatsr::big_attach(ss_file)

  rownames_file <- file.path(
    ss_dir,
    paste(hemi, measure, 'ss.rownames.csv', sep = '.')
  )
  ss_rownames <- scan(
    file = rownames_file,
    what = character(),
    sep = "\n",
    quiet = TRUE
  )

  output <- data.frame('folder_id' = ss_rownames)

  for (cluster in seq_len(max(clusters))) {
    mask <- clusters == cluster
    ss_subset <- ss[, mask, drop = FALSE]
    if (fun == 'mean') {
      med_meas <- rowMeans(ss_subset)
    } else {
      med_meas <- apply(ss_subset, 1, stats::median)
    }
    output[paste(
      fun,
      hemi,
      measure,
      stack,
      paste0('cluster', cluster),
      sep = '_'
    )] <- med_meas
  }

  return(output)
}


#' @title Share results with git, without the individual-level data
#'
#' @description
#' Prints the lines to add to a `.gitignore` so that a git repository holds
#' the group-level results of a project (the maps and summaries that
#' [summarize_results()], [get_maps()], the plotting functions and the
#' [verywiseWIZard](https://github.com/SereDef/verywise-wizard) read) and
#' nothing else: no super-subject matrices, lists of observation IDs,
#' residuals or other data of individual participants, and none of the large
#' intermediate files (file-backed matrices, TFCE permutations, logs).
#'
#' The lines work as a whitelist: they ignore everything in `res_dir`, then
#' let through only the files listed below. A file `verywise` does not
#' recognise therefore stays out of the repository.
#'
#' @param res_dir Path to the results folder: one model's output directory,
#'   or a folder that contains several of them (in sub-folders).
#' @param fit The model fit maps to keep: any of `"aic"`, `"r2"`, `"r2adj"`,
#'   `"sigma"` ([run_vw_lm()]); `"r2c"`, `"r2m"`, `"icc"` (all the ICC maps,
#'   `icc1`, `icc2`, ...), `"singular"` ([run_vw_lmm()]); `"lambda"`
#'   ([run_vw_fastlmm()]); and `"sigma2"`, `"tau2"` of runs before 1.4.0.
#'   The default keeps those the results wizard shows first: `c("aic", "r2",
#'   "r2adj", "r2c", "r2m", "icc")`. `NULL` keeps none.
#' @param include Other per-term maps to keep, beyond the coefficients and the
#'   cluster maps: any of `"se"`, `"p"`, `"fdr"`, `"tfce.p"`, `"maxt.p"` and
#'   `"cov"` (the covariance saved with `save_cov`). [vw_contrast()] needs
#'   `c("se", "cov")`. Default `NULL`.
#' @param verbose Logical. Print the lines and what they keep (default
#'   `TRUE`).
#'
#' @details
#' Always kept, in every folder below `res_dir`:
#' * the summary files, `*.model.summary.yml` and `*.meta.summary.yml`, and
#'   `stack_names.txt`;
#' * the coefficient maps, `*.coef.mgh`;
#' * the cluster maps of every correction, `*.sig.ocn.mgh`;
#' * the `<site>.tar.gz` files made by [compress_local()], once checked to
#'   hold only the site-level sums [run_vw_fed_aggr()] reads (they are listed
#'   by name, so run `generate_gitignore()` again after adding one);
#' * any other `.gitignore`.
#'
#' The maps are matched by their name, so results added later are covered
#' too, as long as they are inside `res_dir`.
#'
#' When `res_dir` is inside a git repository, the lines are written for the
#' `.gitignore` at the root of the repository (the patterns start with the
#' path of `res_dir` in it). Otherwise they are written for a `.gitignore`
#' placed in `res_dir` itself.
#'
#' With `verbose = TRUE`, the files now in `res_dir` are sorted by these
#' rules, and a summary says how many are kept and what is left out (e.g. the
#' super-subject matrices), so that you can check before committing.
#'
#' @returns Invisibly, the lines, as a character vector. Write them to a file
#'   with e.g. `cat(lines, file = ".gitignore", sep = "\n", append = TRUE)`.
#'
#' @seealso `vignette("08-inspect-results")`.
#'
#' @examplesIf dir.exists("path/to/results")
#' generate_gitignore("path/to/results")
#' # With the p-value maps, and what vw_contrast() needs
#' generate_gitignore("path/to/results", include = c("p", "se", "cov"))
#'
#' @export
#'
generate_gitignore <- function(
  res_dir,
  fit = c("aic", "r2", "r2adj", "r2c", "r2m", "icc"),
  include = NULL,
  verbose = TRUE
) {
  if (!dir.exists(res_dir)) {
    vw_error("Results folder does not exist: {.path {res_dir}}.")
  }
  check_gitignore_choice(fit, names(GITIGNORE_FIT_MAPS), "fit")
  check_gitignore_choice(include, names(GITIGNORE_OTHER_MAPS), "include")

  res_dir <- normalizePath(res_dir)
  files <- list.files(res_dir, recursive = TRUE, all.files = TRUE)
  # When the results folder is the repository itself
  files <- files[!startsWith(files, ".git/")]
  tarballs <- shareable_tarballs(res_dir, files)

  rules <- gitignore_rules(fit, include, tarballs)

  git_root <- find_git_root(res_dir)
  in_repo <- if (is.null(git_root)) "" else relative_path(res_dir, git_root)
  base <- if (nzchar(in_repo)) {
    paste0("/", escape_gitignore(in_repo), "/")
  } else {
    "/"
  }
  lines <- c(
    "# >>> verywise: group-level results only (generate_gitignore()) >>>",
    paste0(ifelse(rules$keep, "!", ""), base, rules$glob),
    "# <<< verywise <<<"
  )

  if (verbose) {
    target <- if (is.null(git_root)) res_dir else git_root
    vw_message(c(
      "i" = "Add these lines to:",
      " " = "{.path {file.path(target, '.gitignore')}}"
    ))
    cli::cli_verbatim(c("", lines, ""))
    report_gitignore(res_dir, files, rules)
  }

  invisible(lines)
}


# The maps `generate_gitignore()` can keep, and their file name patterns
GITIGNORE_FIT_MAPS <- list(
  aic = "*.aic.mgh",
  r2 = "*.r2.mgh",
  r2adj = "*.r2adj.mgh",
  sigma = "*.sigma.mgh",
  r2c = "*.r2c.mgh",
  r2m = "*.r2m.mgh",
  icc = c("*.icc.mgh", "*.icc[0-9]*.mgh"),
  singular = "*.singular.mgh",
  lambda = "*.lambda.mgh",
  sigma2 = "*.sigma2.mgh",
  tau2 = "*.tau2.mgh"
)
GITIGNORE_OTHER_MAPS <- list(
  se = "*.se.mgh",
  p = "*.p.mgh",
  fdr = "*.fdr.mgh",
  tfce.p = "*.tfce.p.mgh",
  maxt.p = "*.maxt.p.mgh",
  cov = "*.cov.mgh"
)


#' @title Check the maps asked for in `generate_gitignore()`
#' @noRd
check_gitignore_choice <- function(
  x,
  allowed,
  arg,
  call = rlang::caller_env()
) {
  unknown <- setdiff(x, allowed)
  if (length(unknown)) {
    vw_error(
      c(
        "Unknown {.arg {arg}} map{?s}: {.val {unknown}}.",
        "i" = "Choose from {.or {.val {allowed}}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}


#' @title The rules of the `.gitignore`, in order
#'
#' @description
#' One rule per line: a pattern relative to the results folder and whether it
#' keeps (`!`) or ignores what it matches. As in git, the last rule that
#' matches a file decides. The same rules write the `.gitignore` and sort the
#' files in `report_gitignore()`, so the two always agree.
#'
#' @param fit,include As in `generate_gitignore()`.
#' @param tarballs Paths (relative to the results folder) of the
#'   `compress_local()` files to keep.
#'
#' @returns A `data.frame` with columns `glob`, `keep`, and `regex`, the
#'   pattern as a regular expression on the path relative to the results
#'   folder.
#'
#' @noRd
gitignore_rules <- function(fit, include, tarballs = character()) {
  in_any_folder <- function(x) {
    if (length(x)) paste0("**/", x) else character()
  }

  keep <- c(
    in_any_folder(c(
      ".gitignore",
      "stack_names.txt",
      "*.model.summary.yml",
      "*.meta.summary.yml",
      "*.coef.mgh",
      "*.sig.ocn.mgh"
    )),
    in_any_folder(unlist(GITIGNORE_FIT_MAPS[fit], use.names = FALSE)),
    in_any_folder(unlist(GITIGNORE_OTHER_MAPS[include], use.names = FALSE))
  )
  # `*.p.mgh` also matches the TFCE and maxT p-value maps: ignore those again
  # unless they were asked for too
  reignore <- if ("p" %in% include) {
    in_any_folder(unlist(
      GITIGNORE_OTHER_MAPS[setdiff(c("tfce.p", "maxt.p"), include)],
      use.names = FALSE
    ))
  }

  rules <- data.frame(
    glob = c(
      # Everything in the results folder, but still look inside its
      # sub-folders (git cannot re-include a file in an ignored folder)
      "**",
      "**/",
      keep,
      reignore,
      vapply(tarballs, escape_gitignore, character(1), USE.NAMES = FALSE)
    ),
    keep = c(
      FALSE,
      TRUE,
      rep(TRUE, length(keep)),
      rep(FALSE, length(reignore)),
      rep(TRUE, length(tarballs))
    )
  )
  rules$regex <- vapply(
    rules$glob,
    glob_to_regex,
    character(1),
    USE.NAMES = FALSE
  )
  rules
}


#' @title A `.gitignore` pattern as a regular expression
#'
#' @description
#' For the patterns `gitignore_rules()` writes: a leading `**/` matches any
#' folder (or none), `**` alone everything, `*` any characters but `/`, and
#' `[...]` a character class. A trailing `/` (folders) never matches a file.
#'
#' @noRd
glob_to_regex <- function(glob) {
  if (endsWith(glob, "/")) {
    return("(?!)")
  }
  if (glob == "**") {
    return("^.*$")
  }
  prefix <- ""
  if (startsWith(glob, "**/")) {
    prefix <- "(.*/)?"
    glob <- substring(glob, 4)
  }
  chars <- strsplit(glob, "")[[1]]
  out <- character()
  i <- 1L
  while (i <= length(chars)) {
    ch <- chars[i]
    if (ch == "\\" && i < length(chars)) {
      i <- i + 1L
      out <- c(out, paste0("\\", chars[i]))
    } else if (ch == "*") {
      out <- c(out, "[^/]*")
    } else if (ch == "?") {
      out <- c(out, "[^/]")
    } else if (ch == "[") {
      close <- which(chars[-(1:i)] == "]")[1] + i
      out <- c(out, paste(chars[i:close], collapse = ""))
      i <- close
    } else {
      out <- c(out, gsub("([][{}()+.^$|\\\\?*])", "\\\\\\1", ch))
    }
    i <- i + 1L
  }
  paste0("^", prefix, paste(out, collapse = ""), "$")
}


#' @title Escape the characters a `.gitignore` pattern treats specially
#' @noRd
escape_gitignore <- function(path) {
  x <- gsub("([\\\\*?\\[!#])", "\\\\\\1", path)
  # Trailing spaces are dropped by git unless escaped
  sub("( +)$", "\\\\\\1", x)
}


#' @title The `compress_local()` files in a results folder
#'
#' @description
#' The `.tar.gz` files that hold only what [run_vw_fed_aggr()] reads from a
#' site: its `XtY` and `psumsY` matrices and its `static.rds`.
#'
#' @returns Their paths, relative to `res_dir`.
#'
#' @noRd
shareable_tarballs <- function(res_dir, files) {
  tars <- files[endsWith(files, ".tar.gz")]
  site_file <- "\\.(XtY\\.(rds|bk)|psumsY\\.(rds|bk)|static\\.rds)$"
  ok <- vapply(
    tars,
    \(f) {
      contents <- tryCatch(
        utils::untar(file.path(res_dir, f), list = TRUE),
        error = \(e) character()
      )
      contents <- contents[!endsWith(contents, "/")]
      length(contents) > 0L && all(grepl(site_file, basename(contents)))
    },
    logical(1)
  )
  tars[ok]
}


#' @title The root of the git repository a folder is in
#' @returns Its path, or `NULL` when the folder is not in a repository.
#' @noRd
find_git_root <- function(path) {
  path <- normalizePath(path)
  repeat {
    if (file.exists(file.path(path, ".git"))) {
      return(path)
    }
    parent <- dirname(path)
    if (parent == path) {
      return(NULL)
    }
    path <- parent
  }
}


#' @noRd
relative_path <- function(path, root) {
  if (identical(path, root)) {
    return("")
  }
  substring(path, nchar(root) + 2L)
}


#' @title Say what a `.gitignore` keeps of the files in a results folder
#' @noRd
report_gitignore <- function(res_dir, files, rules) {
  files <- files[basename(files) != ".DS_Store"]
  decided <- rep(NA, length(files))
  for (k in seq_len(nrow(rules))) {
    hit <- grepl(rules$regex[k], files, perl = TRUE)
    decided[hit] <- rules$keep[k]
  }
  kept <- files[decided %in% TRUE]
  left <- files[!decided %in% TRUE]

  if (!length(files)) {
    vw_message(c("i" = "The folder is empty for now."))
    return(invisible(NULL))
  }

  kinds <- c(
    "super-subject matrices" = "supersubject\\.(bk|rds)$|\\.ss\\.(bk|rds)$",
    "lists of observation IDs" = "rownames\\.csv$",
    "residuals" = "residuals\\.(mgh|bk|rds)$",
    "data tables (e.g. phenotype files)" = "\\.(csv|tsv|txt|sav|dta|xlsx?)$",
    "TFCE permutations" = "\\.tfce\\.perm\\.rds$",
    "federated site files" = "\\.(XtY|psumsY)\\.(bk|rds)$|\\.static\\.rds$",
    "file-backed matrices" = "\\.(bk|rds)$",
    "logs" = "\\.log$",
    "archives not made by compress_local()" = "\\.(tar\\.gz|tgz|zip|tar)$",
    "maps not asked for" = "\\.mgh$"
  )
  kind <- rep("other files", length(left))
  for (k in rev(names(kinds))) {
    kind[grepl(kinds[[k]], left)] <- k
  }

  lines <- c(
    "v" = paste0(
      "Keeps ",
      length(kept),
      " file",
      if (length(kept) != 1L) "s",
      " (",
      format(
        structure(
          sum(file.size(file.path(res_dir, kept))),
          class = "object_size"
        ),
        units = "auto",
        standard = "SI"
      ),
      ")"
    )
  )
  if (length(left)) {
    lines <- c(lines, "i" = paste0("Leaves out ", length(left), ":"))
    counts <- table(factor(kind, levels = c(names(kinds), "other files")))
    counts <- counts[counts > 0]
    lines <- c(
      lines,
      stats::setNames(
        paste0(names(counts), ": ", counts),
        rep(" ", length(counts))
      )
    )
  }

  # The optional maps there are, but that were not asked for
  optional <- c(GITIGNORE_FIT_MAPS, GITIGNORE_OTHER_MAPS)
  missed <- names(optional)[vapply(
    optional,
    \(globs) {
      any(vapply(
        globs,
        \(g) any(grepl(glob_to_regex(paste0("**/", g)), left, perl = TRUE)),
        logical(1)
      ))
    },
    logical(1)
  )]
  if (length(missed)) {
    lines <- c(
      lines,
      "i" = paste0(
        "Also there, if you want them: ",
        paste(missed, collapse = ", "),
        " (with {.arg fit} or {.arg include})."
      )
    )
  }
  vw_message(lines)
  invisible(NULL)
}
