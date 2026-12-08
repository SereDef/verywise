# Keep the header at the top of every R/*.R file up to date.
#
# Each file starts with a boxed comment: a short description of what the file
# is for, written by hand, followed by the list of what the file defines, which
# this script generates:
#
#   # =============================================================================
#   # <what the file is for>
#   #
#   # Exported:
#   #   tfce_control()
#   # Internal:
#   #   correct_tfce()
#   # Constants:
#   #   MTC_METHODS
#   # =============================================================================
#
# Run it from the package root after moving, adding or removing a function
# (and after `devtools::document()`, which it reads NAMESPACE from):
#
#   Rscript dev/update_file_headers.R          # rewrite the lists
#   Rscript dev/update_file_headers.R --check  # only report stale headers
#
# A file without a header is reported, not given one: write its description
# first (just the box and the description), then run the script.

BAR <- paste0("# ", strrep("=", 77))
SECTIONS <- c("# Exported:", "# Internal:", "# Constants:")

# Top-level definitions of a file: name, whether it is a function
file_defs <- function(path) {
  exprs <- parse(path, keep.source = FALSE, encoding = "UTF-8")
  defs <- lapply(exprs, function(e) {
    if (!is.call(e) || !deparse(e[[1]]) %in% c("<-", "=")) return(NULL)
    if (!is.name(e[[2]])) return(NULL) # e.g. `env$field <- ...`
    rhs <- e[[3]]
    is_fun <- is.call(rhs) && identical(rhs[[1]], as.name("function"))
    data.frame(name = as.character(e[[2]]), is_fun = is_fun)
  })
  do.call(rbind, defs)
}

# Names a user can call: exports, plus S3 methods for a generic that is not
# internal to the package (e.g. print(), imp2list())
exported_names <- function(all_funs) {
  ns <- parseNamespaceFile(basename(getwd()), "..", mustExist = FALSE)
  methods <- ns$S3methods
  internal_generic <- methods[, 1] %in% setdiff(all_funs, ns$exports)
  c(ns$exports, paste(methods[!internal_generic, 1], methods[!internal_generic, 2], sep = "."))
}

render_list <- function(defs, exported) {
  fun <- defs$name[defs$is_fun]
  block <- function(title, x, suffix = "") {
    if (length(x)) c(title, paste0("#   ", x, suffix))
  }
  c(
    block("# Exported:", fun[fun %in% exported], "()"),
    block("# Internal:", fun[!fun %in% exported], "()"),
    block("# Constants:", defs$name[!defs$is_fun])
  )
}

update_header <- function(path, exported) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (!length(lines) || lines[1] != BAR) return("missing")
  end <- which(lines == BAR)[2]
  if (is.na(end)) return("missing")

  body <- lines[seq_len(end - 1)][-1]
  first_list <- which(body %in% SECTIONS)
  prose <- if (length(first_list)) body[seq_len(first_list[1] - 1)] else body
  while (length(prose) && prose[length(prose)] == "#") prose <- prose[-length(prose)]

  defs <- file_defs(path)
  if (is.null(defs)) defs <- data.frame(name = character(), is_fun = logical())
  listing <- render_list(defs, exported)
  header <- c(BAR, prose, if (length(listing)) c("#", listing), BAR)

  new <- c(header, lines[-seq_len(end)])
  if (identical(new, lines)) return("ok")
  if (!CHECK) writeLines(new, path, useBytes = TRUE)
  "updated"
}

CHECK <- "--check" %in% commandArgs(TRUE)
files <- list.files("R", pattern = "\\.R$", full.names = TRUE)
all_funs <- unlist(lapply(files, \(f) {
  d <- file_defs(f)
  d$name[d$is_fun]
}))
exported <- exported_names(all_funs)
status <- vapply(files, update_header, "", exported = exported)

for (s in c("missing", "updated")) {
  if (any(status == s)) {
    cat(sprintf("%s %s:\n", if (s == "updated" && CHECK) "stale" else s, "headers"))
    cat(paste0("  ", names(status)[status == s], "\n"), sep = "")
  }
}
if (CHECK && any(status != "ok")) quit(status = 1)
