# =============================================================================
# setup_freesurfer(): check the FreeSurfer installation and set the environment
# variables its command-line tools need.
#
# Internal:
#   setup_freesurfer()
# =============================================================================

setup_freesurfer <- function(FS_HOME, verbose = TRUE) {
  # Set up the necessary FreeSurfer global variables
  # NOTE: `||` (not `|`) so that a NULL `FS_HOME` short-circuits instead of
  # producing a zero-length condition
  if (is.null(FS_HOME) || !nzchar(FS_HOME)) {
    if (!nzchar(Sys.getenv("FREESURFER_HOME"))) {
      vw_error("FREESURFER_HOME needs to be specified or set up.")
    }
    # This is the default already but I recall that in case the user set this
    # after the package was compiled
    FS_HOME <- Sys.getenv("FREESURFER_HOME")
  } else {
    # `system()` runs through /bin/sh, which is dash (not bash) on Debian and
    # Ubuntu: it has no `source` builtin, so use the portable `.` instead
    exit_code <- system(
      paste(
        ".",
        shQuote(file.path(FS_HOME, "SetUpFreeSurfer.sh")),
        "2>/dev/null"
      ),
      ignore.stdout = TRUE
    )

    if (exit_code != 0) {
      # --> sourcing failed
      vw_error("{.path {FS_HOME}} is not a FREESURFER_HOME directory.")
    }

    Sys.setenv(FREESURFER_HOME = FS_HOME)
  }

  vw_message(
    "Using FreeSurfer version {.val3 { basename(FS_HOME) }}",
    type = 'note',
    verbose = verbose
  )

  if (!nzchar(Sys.getenv("SUBJECTS_DIR"))) {
    Sys.setenv(SUBJECTS_DIR = file.path(FS_HOME, "subjects"))
  }
  # Add $FREESURFER_HOME/bin to $PATH (if not there already) so that FreeSurfer
  # commands can also be called from RStudio
  fs_bin <- file.path(FS_HOME, "bin")
  if (!fs_bin %in% strsplit(Sys.getenv("PATH"), ":", fixed = TRUE)[[1]]) {
    Sys.setenv(PATH = paste(Sys.getenv("PATH"), fs_bin, sep = ":"))
  }
  return(invisible(NULL))
}
