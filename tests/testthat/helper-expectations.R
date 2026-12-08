# File-system expectations that name the offending paths on failure
expect_file_exists <- function(...) {
  paths <- c(...)
  missing <- paths[!file.exists(paths)]
  expect(
    length(missing) == 0,
    sprintf(
      "Expected file(s) to exist, but missing:\n%s",
      paste0("* ", missing, collapse = "\n")
    )
  )
  invisible(paths)
}

expect_dir_exists <- function(path) {
  expect(
    dir.exists(path),
    sprintf("Expected directory '%s' to exist.", path)
  )
  invisible(path)
}

expect_no_file <- function(...) {
  paths <- c(...)
  present <- paths[file.exists(paths)]
  expect(
    length(present) == 0,
    sprintf(
      "Expected file(s) not to exist, but found:\n%s",
      paste0("* ", present, collapse = "\n")
    )
  )
  invisible(paths)
}

# Snapshot transform: hide temporary paths and timings, which change per run
scrub_snapshot <- function(x) {
  tmp <- unique(c(tempdir(), normalizePath(tempdir(), mustWork = FALSE)))
  for (t in tmp) {
    x <- gsub(t, "<tmp>", x, fixed = TRUE)
  }
  x <- gsub("<tmp>/+[A-Za-z]+[0-9a-f]{6,}", "<tmp>/<dir>", x)
  # paths that cli truncated before the temp dir name
  x <- gsub("(/private)?/var/folders/[^' ]*|/tmp/Rtmp[^' ]*", "<tmp>...", x)
  # the pipeline header ends with the package version, padded to the width
  x <- gsub("-+ verywise v[0-9.]+ -+$", "--- verywise <version> --", x)
  gsub("\\[[0-9.]+m?s\\]", "[<time>]", x)
}
