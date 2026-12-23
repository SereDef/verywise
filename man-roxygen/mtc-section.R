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
#' falls back to `"rft"`, which tests the same cluster-wise hypothesis with a
#' Gaussian random field approximation instead of a simulation. The
#' approximation needs a smoothness (FWHM) well above the vertex spacing
#' (about 0.7 mm at `fsaverage`, 1.5 at `fsaverage6`, 2.9 at `fsaverage5`, 5.7
#' at `fsaverage4` and 10.6 at `fsaverage3`), so results on the coarsest
#' templates are exploratory. The substitution is reported at runtime, and the
#' outputs name the method that actually ran (`rft_clust`, `*.grf.*`, and
#' `multiple_testing_correction` in the model summary).
#'
#' \strong{Choosing the cluster-forming threshold.} The Monte Carlo and random
#' field methods assume a Gaussian spatial autocorrelation. In Greve & Fischl
#' (2018) they kept the false positive rate near 5% for thickness and volume
#' with a cluster-forming threshold of p < 0.001 (`mcz_thr = 30`), or p < 0.005
#' with FWHM > 10 mm. For surface area they needed both p < 0.001 and FWHM > 10
#' mm; at more liberal thresholds the rate rose to 20-30%. Permutation-based
#' correction (`"tfce"`) makes no such assumption.
#'
#' \strong{Smoothness of mixed models.} The smoothness is estimated from the
#' marginal residuals, \eqn{y - X\hat\beta}, which keep the (smooth)
#' subject-level deviations. This is what drives the statistic of
#' between-subject terms; for within-subject terms it overestimates the
#' smoothness, which is conservative.
#'
#' \strong{Two hemispheres.} Each call analyses one hemisphere. The default
#' cluster-wise threshold (`cwp_thr = 0.025`) and the default TFCE threshold
#' (`tfce_control(p = 0.025)`) are 0.05 Bonferroni-corrected for the two
#' hemispheres. The FDR correction counts the vertices of the template's
#' cortex mask, so the number of tests is the same for every model.
#'
#' \strong{What is recorded.} Each correction writes its own maps (see
#' `vignette("11-multiple-testing-correction")` for the file names). TFCE writes
#' `.tfce.p.mgh`, `.maxt.p.mgh` and `.tfce.sig.ocn.mgh` for the terms in
#' `tfce_control(terms = )`, plus the permutation null (`.tfce.perm.rds`) with
#' `save_optional_cluster_info = TRUE`. The `.model.summary.yml` file reports:
#' \itemize{
#'   \item `multiple_testing_correction`: the corrections actually applied;
#'   \item `cluster_correction`: the settings of each cluster-forming method
#'     that ran (`mcz`, `rft`, `tfce`);
#'   \item `results`: one entry per term, with `coef_summary` and, for each
#'     cluster-forming method that ran on that term, `n_<method>_clusters` and
#'     (when there are clusters) `<method>_cluster_summary`, one row per
#'     cluster. The TFCE rows give the vertex with the largest |t| as
#'     `peak_id`, and the number of the cluster's vertices that are
#'     significant on their own (`maxt.p <= p`) as `n_maxt_sig`. `peak_id` is
#'     numbered from 0, as in FreeSurfer, for every method.
#' }
#'
#' See `vignette("11-multiple-testing-correction")` for how to choose between
#' them.
#'
#' Greve, D.N. & Fischl, B. (2018). False positive rates in surface-based
#' anatomical analysis. *NeuroImage*, 171, 6-14.
#' \doi{10.1016/j.neuroimage.2017.12.072}
