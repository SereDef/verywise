# =============================================================================
# Package hooks run when the package is loaded or attached.
#
# Internal:
#   .onLoad()
#   .onAttach()
# =============================================================================

# Session setup, run whenever the namespace is loaded (also via `verywise::`
# and in non-interactive / batch jobs such as SLURM, which `.onAttach()` skips)
.onLoad <- function(libname, pkgname) {
  # Use FORK for bigstatsr on Unix to avoid PSOCK connection stacking
  if (.Platform$OS.type == "unix") {
    op <- getOption("bigstatsr.cluster.type")
    if (is.null(op) || op == "PSOCK") {
      options(bigstatsr.cluster.type = "FORK")
    }
  }
  invisible()
}

# Start-up message
.onAttach <- function(libname, pkgname) {
  version <- utils::packageVersion(pkgname)

  # Be quiet in non-interactive / batch contexts (CRAN, R CMD check, SLURM)
  if (!interactive()) {
    packageStartupMessage(sprintf("Loaded %s %s", pkgname, version))
    return(invisible())
  }

  if (!requireNamespace("cli", quietly = TRUE)) {
    packageStartupMessage(
      sprintf("Welcome, %s user! This is version: %s", pkgname, version)
    )
    return(invisible())
  }

  welcome <- function() {
    cli::cli_inform(
      cli::cli({
        cli::cli_div(
          id = "welcome",
          theme = list(
            ".pkg" = list(color = "cyan", `font-weight` = "bold"),
            ".v" = list(color = "cyan"),
            ".url" = list(color = "silver", `font-style` = "italic")
          )
        )
        cli::cli_text(
          "Welcome {.pkg verywise} user! This is version {.v {version}} {cli::symbol$smiley}"
        )
        cli::cli_alert_info(
          "For docs, questions and bug reports: {.url https://github.com/SereDef/verywise}"
        )
        cli::cli_end()
      }),
      class = "packageStartupMessage"
    )
  }

  welcome()

  # reticulate is only used to plot for now so in Suggests
  # reticulate::py_require(c("nilearn", "numpy", "matplotlib",
  #                         "plotly", "kaleido", "choreographer", "logistro"))
}

# `chunk`, `i` and `pp` are `foreach()` loop variables, bound by the backend
utils::globalVariables(c("roi_lobe", "vw_count", "vw_prop", "chunk", "i", "pp"))
