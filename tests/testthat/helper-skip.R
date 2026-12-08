skip_if_no_freesurfer <- function(env = parent.frame()) {
  fs_home_bk <- "/Applications/freesurfer/7.4.1" # mac only fallback

  fs_home <- if (dir.exists(fs_home_bk)) {
    fs_home_bk
  } else {
    Sys.getenv("FREESURFER_HOME")
  }

  # Skip if we ended up with an empty path or a non-existent directory
  if (!nzchar(fs_home) || !dir.exists(fs_home)) {
    testthat::skip("FreeSurfer not found in FREESURFER_HOME")
  }

  # Make the resolved path visible to the code under test. Several functions
  # (e.g. `plot_vw_surf()` via `resolve_mesh()`) read FREESURFER_HOME from the
  # environment rather than taking it as an argument, so without this they
  # silently fall back to downloading nilearn meshes -- which is a different
  # code path than the one these tests (and their snapshots) describe.
  # Note: `R CMD check` does not pass FREESURFER_HOME on to the test process.
  # The variable is restored when the calling test ends.
  withr::local_envvar(FREESURFER_HOME = fs_home, .local_envir = env)

  invisible(fs_home)
}
