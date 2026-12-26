# Interactive brain maps (plot_vw_surf() with to_file = NULL) are still built
# and checked, but not opened, unless VW_SHOW_PLOTS=true:
#   Sys.setenv(VW_SHOW_PLOTS = "true"); devtools::test(filter = "plot")
if (testthat::is_testing() && !identical(Sys.getenv("VW_SHOW_PLOTS"), "true")) {
  withr::local_options(
    viewer = function(url, ...) invisible(url),
    .local_envir = testthat::teardown_env()
  )
}
