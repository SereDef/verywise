#' @section Multiple testing correction:
#'
#' Not every pipeline supports every strategy:
#'
#' | **function** | **model** | **`mtc` options** | **default** |
#' |---|---|---|---|
#' | [run_vw_lm()] | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
#' | [run_vw_fastlmm()] | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
#' | [run_vw_lmm()] | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
#' | [run_vw_slowlmm()] | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
#' | [run_vw_meta()] | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
#' | [run_vw_fed_aggr()] | federated / distributed linear mixed model | `"fdr"`, and `"mcz"`/`"rft"` with a supplied `fwhm` | `"fdr"` |
#' | [run_voxw_lmm()] | voxel-wise linear mixed model | `"fdr"` only, not configurable | `"fdr"` |
#'
#' `mtc` accepts a **vector**, so several strategies can be combined in one
#' run (e.g. `mtc = c("mcz", "rft")`); each writes its own output maps.
#'
#' \strong{Why only some pipelines offer `"tfce"`.} It needs a permutation
#' null, i.e. the whole statistic map refitted hundreds of times, which is only
#' affordable where the model is solved in closed form and vectorized over
#' vertices: [run_vw_lm()] and [run_vw_fastlmm()]. The [lme4::lmer()]-based
#' pipelines fit one model per vertex, so the same null would mean hundreds of
#' thousands of optimizer runs per permutation.
#'
#' For repeated measures, observations are also not freely exchangeable.
#' [run_vw_fastlmm()] handles that with restricted permutation, shuffling within
#' and between the exchangeability blocks its grouping factor induces.
#'
#' \strong{Why the cluster-wise methods are restricted in two pipelines.}
#' [run_voxw_lmm()] works on volumes, while the machinery here is surface-based
#' (`mris_fwhm` and `mri_surfcluster`), so they are unavailable there.
#' [run_vw_fed_aggr()] only ever sees per-site sufficient statistics, never
#' individual-level data, so it cannot *estimate* a smoothness: no site fits a
#' model locally, so the residuals `mris_fwhm` measures are never computed
#' anywhere. It accepts one through its `fwhm` argument instead, and then
#' corrects clusters normally. Nothing can be permuted there either way, which
#' is why `"tfce"` stays out.
#'
#' \strong{Why `"mcz"` is not always available in practice.} It needs the Monte
#' Carlo simulation tables that FreeSurfer only ships for `fsaverage`. At a
#' lower-resolution `fs_template` there is nothing to look up, so `verywise`
#' falls back to `"rft"`, which derives the same cluster-level inference
#' analytically and needs no tables. The substitution is reported at runtime,
#' and the outputs name the method that actually ran (`rft_clust`, `*.grf.*`,
#' and `multiple_testing_correction` in the model summary).
#'
#' See `vignette("09-multiple-testing-correction")` for how to choose between
#' them.
