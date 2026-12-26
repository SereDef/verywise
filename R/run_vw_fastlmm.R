# =============================================================================
# run_vw_fastlmm(): vertex-wise random-intercept linear mixed models solved in
# closed form (see helpers_lambda_search.R).
#
# Exported:
#   run_vw_fastlmm()
# =============================================================================

#' @title Run a vertex-wise linear mixed model in closed form (fast)
#'
#' @description
#' Fits a vertex-wise linear mixed model with **one random intercept**, solving
#' it in closed form and vectorized over vertices rather than calling
#' [lme4::lmer()] once per vertex. For the common
#' `vw_thickness ~ ... + (1 | id)` design this makes it dramatically faster
#' than [run_vw_lmm()], and it is the only mixed-model pipeline that can offer
#' permutation-based correction (`mtc = "tfce"`).
#'
#' The price is generality: random slopes, nested and crossed random effects are
#' **not** supported and are rejected rather than approximated. Use
#' [run_vw_lmm()] for those.
#'
#' @param formula A model formula with exactly one random intercept, in `lme4`
#'   syntax. The outcome should be a supported brain surface metric (see
#'   [run_vw_lmm()]). Example: `vw_thickness ~ age * sex + site + (1 | id)`.
#' @param pheno A `data.frame`/`tibble` with the phenotype data (in **long**
#'   format), a (list of) imputed dataset(s), or a path to a file. See
#'   [run_vw_lmm()].
#' @param subj_dir Character string: path to the FreeSurfer data directory.
#' @param outp_dir Character string: output directory for results.
#' @param hemi Character string: `"lh"` (default) or `"rh"`.
#' @param fs_template Character string specifying the FreeSurfer template, see
#'   [count_vertices()]. Default: `"fsaverage"`.
#' @param apply_cortical_mask Logical, whether to exclude non-cortical vertices.
#'   Default: `TRUE`.
#' @param folder_id Character string naming the column in `pheno` holding the
#'   subject directory names. Default: `"folder_id"`.
#' @param tolerate_surf_not_found Integer: how many missing surface files to
#'   tolerate. Default: `20L`.
#' @param REML Logical. Optimize the restricted likelihood (`TRUE`, default) or
#'   the likelihood. Use `REML = FALSE` if you intend to compare models by AIC.
#'   Must be `FALSE` with `weights`.
#' @param weights Optional **participant-level** weights, e.g. inverse
#'   probability of participation weights: the name of a column in the
#'   phenotype data or a numeric vector with one value per row. They must be
#'   the same for all rows (visits) of a participant. The model is then fitted
#'   by weighted pseudo-likelihood and standard errors are cluster-robust; see
#'   "Weights" in Details. Default: `NULL` (no weights).
#' @param lambda_search Settings for the variance-ratio
#'   (\eqn{\lambda = \tau^2/\sigma^2}) search: a [lambda_search_control()] object, a
#'   named `list` of its arguments (`grid`, `n_refine`, `n_refine_rounds`), or
#'   `NULL` (default) for the defaults. See Details.
#' @param seed Integer random seed. Default: 3108.
#' @param n_cores Integer number of CPU cores. Default: 1.
#' @param chunk_size Integer number of vertices per chunk. Default: 1000.
#' @param mtc Character vector: multiple testing correction strategy (or
#'   strategies), see the section below. Unlike the other mixed-model pipelines
#'   this one **does** support `"tfce"`. Default: `"mcz"`.
#' @param tfce_control Settings for `mtc = "tfce"`, built with
#'   [tfce_control()]. Required when `"tfce" %in% mtc`.
#' @param FS_HOME Character string: the FreeSurfer home directory.
#' @param fwhm Numeric smoothing kernel full-width half-maximum of the input
#'   surfaces. Default: 10.
#' @param mcz_thr Numeric cluster-forming threshold, as
#'   \eqn{-10 \times \log_{10}(p)}. Default: 30 (i.e. p < 0.001).
#' @param cwp_thr Numeric cluster-wise p-value threshold, in \[0, 0.05\].
#'   Default: 0.025.
#' @param save_optional_cluster_info Logical. Save additional output from the
#'   `mri_surfcluster` call (see [compute_clusters()]) and, with
#'   `mtc = "tfce"`, the permutation null of each corrected term
#'   (`.tfce.perm.rds`). Default: `FALSE`.
#' @param save_ss Logical or character: whether (and where) to keep the
#'   super-subject matrix. Default: `FALSE`.
#' @param save_residuals Logical, whether to save the residual matrix.
#'   Default: `FALSE`.
#' @param verbose Logical. Default: `TRUE`.
#'
#' @details
#' \strong{How it works.} With a single random intercept the marginal covariance
#' is block diagonal, \eqn{V = \sigma^2 (I + \lambda ZZ')}, and its inverse has
#' the same shape. The whole fit at a given \eqn{\lambda} then reduces to
#' *group sufficient statistics* of the design and the brain data, so a chunk of
#' vertices is solved with a handful of matrix products. Only the single
#' variance ratio \eqn{\lambda} has to be searched for, which is done on a grid
#' and then refined by bracket narrowing (see [lambda_search_control()]).
#'
#' This is the same algebra that powers the federated pipeline
#' ([run_vw_fed_aggr()]), generalized from study sites to arbitrary grouping
#' factors.
#'
#' \strong{Tuning the variance-ratio search.} The defaults need no attention in
#' normal use. `lambda_search` groups the three knobs that change them:
#'
#' ```r
#' # Grid only, no refinement: faster, but leaves a few percent of
#' # discretisation error on the variance components
#' lambda_search = lambda_search_control(n_refine_rounds = 0)
#'
#' # A plain named list works too, and is completed with the defaults
#' lambda_search = list(grid = seq(0, 5, by = 0.01))
#' ```
#'
#' `grid` is the coarse pass that locates the optimum; `n_refine` is how many
#' points each refinement round places inside the winning bracket, and
#' `n_refine_rounds` how many times that narrowing repeats. Precision is
#' multiplicative in the rounds while the cost is only additive, which is why
#' both are exposed rather than one. [lambda_search_control()] has the full account,
#' including when changing them is worth it (rarely) and when the grid itself
#' needs widening.
#'
#' \strong{Agreement with `lme4`.} Fixed effects and their standard errors agree
#' with [run_vw_lmm()] to within a few tenths of a percent, and the variance
#' components to about one percent, which is orders of magnitude inside their
#' own sampling uncertainty. The residual difference is the discretization of
#' \eqn{\lambda}; raise `n_refine_rounds` in `lambda_search` if you need more,
#' though see [lambda_search_control()] for why that is unlikely to matter.
#'
#' \strong{p-values.} Wald *t*-tests with \eqn{n - p} residual degrees of
#' freedom (with `REML = TRUE` or `FALSE` alike), as in [run_vw_lmm()].
#' \eqn{n - p} counts observations, not participants, so for between-subject
#' terms it is liberal when there are few participants (the "between-within"
#' rule would give roughly the number of participants minus the number of
#' between-subject terms; Pinheiro & Bates, 2000, section 2.4.2). This is
#' negligible at typical cohort sizes.
#'
#' \strong{Weights.} `weights` are participant-level sampling weights, such as
#' the inverse probability of taking part, used to generalise the estimates
#' to a target population. Each participant's log-likelihood contribution is
#' multiplied by their weight (pseudo-likelihood with level-2 weights;
#' Pfeffermann et al., 1998; Rabe-Hesketh & Skrondal, 2006), with maximum
#' likelihood (`REML = FALSE`), and the standard errors are cluster-robust
#' (sandwich over participants, with a \eqn{K/(K-1)} factor and
#' \eqn{K - 1} degrees of freedom for \eqn{K} participants). The estimates
#' match `WeMix::mix()` with level-2 weights. The weights are scale invariant
#' (multiplying all of them by a constant changes nothing), and the AIC is not
#' reported, since it is not defined for a pseudo-likelihood. TFCE is not
#' available with weights: its permutation null is built from model-based
#' standard errors.
#'
#' Weights that differ between visits of the same participant (e.g. inverse
#' probability of attrition at each wave) are not supported, because in a
#' mixed model they would have to be split into a participant and a
#' conditional visit part. If dropout is explained by observed variables
#' (missing at random), include them in the model (with their interactions,
#' if they modify the effects of interest) and fit it without weights: the
#' mixed model is then unbiased. `lme4` weights ([run_vw_lmm()]) are precision
#' weights and not a substitute.
#'
#' \strong{Not supported.} Any random-effect structure other than a single
#' intercept is rejected with a pointer to [run_vw_lmm()].
#'
#' @returns A named `list` of [bigstatsr::FBM] objects: pooled `coef`, `se`,
#'   `p`, the fit statistics `mfit` (variance ratio, ICC, conditional and
#'   marginal \eqn{R^2}, as in [run_vw_lmm()], and AIC) and `resid`, plus one
#'   container per requested correction. Results are also written to disk in
#'   `.mgh` format.
#'
#' @template mtc-section
#'
#' @references
#' Pfeffermann, D., Skinner, C.J., Holmes, D.J., Goldstein, H. & Rasbash, J.
#' (1998). Weighting for unequal selection probabilities in multilevel models.
#' *Journal of the Royal Statistical Society: Series B*, 60(1), 23-40.
#' \doi{10.1111/1467-9868.00106}
#'
#' Pinheiro, J.C. & Bates, D.M. (2000). *Mixed-Effects Models in S and
#' S-PLUS*. Springer. \doi{10.1007/b98882}
#'
#' Rabe-Hesketh, S. & Skrondal, A. (2006). Multilevel modelling of complex
#' survey data. *Journal of the Royal Statistical Society: Series A*, 169(4),
#' 805-827. \doi{10.1111/j.1467-985X.2006.00426.x}
#'
#' @seealso [run_vw_lmm()] for the general (`lme4`) mixed model,
#'   [run_vw_lm()] for single-level models, and
#'   `vignette("11-multiple-testing-correction")`.
#'
#' @author Serena Defina, 2026.
#'
#' @importFrom foreach %dopar%
#'
#' @export
#'
run_vw_fastlmm <- function(
  # Basic settings
  formula,
  pheno,
  subj_dir,
  outp_dir = NULL,
  # Brain data processing
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  apply_cortical_mask = TRUE,
  folder_id = "folder_id",
  tolerate_surf_not_found = 20,
  # Modeling settings
  REML = TRUE,
  weights = NULL,
  lambda_search = NULL,
  # Reproducibility and parallel processing
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  # Cluster estimation
  mtc = 'mcz',
  tfce_control = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  fwhm = 10,
  mcz_thr = 30,
  cwp_thr = 0.025,
  # Output control
  save_optional_cluster_info = FALSE,
  save_ss = FALSE,
  save_residuals = FALSE,
  verbose = TRUE
) {
  vw_init_message('Fast linear mixed model', verbose = verbose)

  hemi <- match.arg(hemi)

  measure <- check_formula(formula)
  model_desc <- paste(as.character(formula)[c(1, 3)], collapse = ' ')

  # Validate the random-effect structure before anything expensive happens
  parts <- unpack_fastlmm_formula(formula)

  vw_message(
    '* Outcome: {.val2 {get_outcome_name(hemi, measure)}}',
    verbose = verbose
  )
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)
  vw_message('* Grouped by: {.val2 {parts$group}}', verbose = verbose)

  # Before start_pipeline(), whose TFCE checks would otherwise first ask
  # for packages this combination cannot use
  check_fastlmm_weights(weights, REML, mtc)

  run <- start_pipeline(
    "run_vw_fastlmm",
    subj_dir = subj_dir,
    outp_dir = outp_dir,
    hemi = hemi,
    measure = measure,
    fs_template = fs_template,
    mtc = mtc,
    tfce_control = tfce_control,
    seed = seed,
    chunk_size = chunk_size,
    n_cores = n_cores,
    fwhm = fwhm,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    FS_HOME = FS_HOME,
    verbose = verbose
  )
  outp_dir <- run$outp_dir
  mtc <- run$mtc
  tfce_control <- run$tfce_control
  n_cores <- run$n_cores

  # Read phenotype data ========================================================
  data_list <- load_pheno(
    pheno,
    formula = formula,
    folder_id = folder_id,
    verbose = verbose
  )
  rm(pheno)

  data1 <- data_list[[1]]

  check_weights(weights, data1)

  # Unpack model ===============================================================
  fixed_terms <- unpack_formula(parts$formula, data1)

  write_stack_names(fixed_terms, outp_dir)

  folder_ids <- data1[, folder_id, drop = TRUE]

  # Brain data =================================================================
  brain <- load_brain_data(
    data_list,
    folder_ids = folder_ids,
    subj_dir = run$subj_dir,
    ss_file = run$ss_file,
    outp_dir = outp_dir,
    save_ss = save_ss,
    measure = measure,
    hemi = hemi,
    fs_template = fs_template,
    n_cores = n_cores,
    fwhm = fwhm,
    tolerate_surf_not_found = tolerate_surf_not_found,
    apply_cortical_mask = apply_cortical_mask,
    chunk_size = chunk_size,
    verbose = verbose
  )
  ss <- brain$ss
  good_verts <- brain$good_verts
  chunk_seq <- brain$chunk_seq
  vw_n <- brain$n_verts
  data_list <- brain$data_list

  fe_n <- length(fixed_terms)
  n_obs <- nrow(data_list[[1]])
  m <- length(data_list)

  vw_message("Statistical model fitting", type = 'step', verbose = verbose)

  # Pre-compute the design and the variance profile ============================
  model_template <- precompile_fastlmm(
    formula = formula,
    data_list = data_list,
    REML = REML,
    lambda_search = lambda_search,
    weights = weights,
    verbose = verbose
  )

  keep_rows <- model_template$keep
  n_obs_effective <- model_template$n_obs

  check_template_terms(model_template$terms, fixed_terms)

  vw_message(
    c(
      "i" = "model includes {.val2 {fe_n}} fixed parameters,
                      {.val2 {model_template$n_groups}} {parts$group} groups and
                      {.val2 {model_template$df_test}} residual degrees of freedom"
    ),
    verbose = verbose
  )

  vw_message(
    c(
      "i" = "variance ratio searched over {.val2 {model_template$n_lambda}}
                      grid points, refined in {.val2 {model_template$n_refine_rounds}}
                      rounds"
    ),
    verbose = verbose
  )

  weights_desc <- describe_weights(weights, model_template$w_obs)
  if (!is.null(weights)) {
    vw_message(
      c(
        "i" = "weighted pseudo-likelihood, participant weights:
               {.val2 {weights_desc}}; cluster-robust standard errors"
      ),
      verbose = verbose
    )
  }

  report_dropped_obs(n_obs, n_obs_effective, verbose = verbose)

  # Prepare FBM output =========================================================
  result_path <- file.path(outp_dir, paste(hemi, measure, sep = "."))

  out <- build_output_fbms(
    result_path,
    n_terms = fe_n,
    n_verts = vw_n,
    n_resid = n_obs_effective,
    n_fit_stats = length(FASTLMM_FIT_STATS),
    verbose = verbose
  )

  log_file <- paste0(result_path, ".issues.log")

  # Parallel analyses ==========================================================
  progress_file <- paste0(result_path, ".progress.log")

  run_chunks(
    chunk_seq,
    label = "mixed models",
    progress_file = progress_file,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose,
    chunk_fun = function(chunk) {
      fit_chunk_closed_form(
        chunk,
        chunk_seq = chunk_seq,
        ss = ss,
        keep_rows = keep_rows,
        out = out,
        log_file = log_file,
        progress_file = progress_file,
        verbose = verbose,
        fit_fun = function(Y) {
          fit_chunk_fastlmm(
            Y = Y,
            template = model_template
          )
        }
      )
    }
  )

  # Post-processing ============================================================
  vw_message("Post-processing", type = 'step', verbose = verbose)

  pval_trans <- get_pval_transforms(mtc)

  result_bk <- convert_to_mgh(
    out,
    result_path,
    fixed_terms = fixed_terms,
    mfit_names = FASTLMM_FIT_STATS,
    stat_names = c(names(out), pval_trans),
    save_resid = save_residuals,
    hemi = hemi,
    fs_template = fs_template,
    verbose = verbose
  )
  on.exit(remove_files(result_bk), add = TRUE)

  model_fit_summary <- summarize_fastlmm_fit(
    fitstats = out$mfit,
    verbose = verbose
  )

  # Cluster-wise correction ====================================================
  corrected <- correct_and_summarize(
    out = out,
    mtc = mtc,
    result_path = result_path,
    outp_dir = outp_dir,
    term_names = fixed_terms,
    hemi = hemi,
    fs_template = fs_template,
    n_verts = vw_n,
    good_verts = good_verts,
    FS_HOME = FS_HOME,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    save_optional_cluster_info = save_optional_cluster_info,
    verbose = verbose
  )

  out <- corrected$out

  on.exit(remove_files(corrected$files_to_remove), add = TRUE)

  # Threshold-free cluster enhancement =========================================
  tfce <- run_tfce(
    out = out,
    mtc = mtc,
    control = tfce_control,
    ss = ss,
    model_template = model_template,
    fixed_terms = fixed_terms,
    good_verts = good_verts,
    chunk_seq = chunk_seq,
    hemi = hemi,
    fs_template = fs_template,
    FS_HOME = FS_HOME,
    result_path = result_path,
    n_verts = vw_n,
    save_optional_cluster_info = save_optional_cluster_info,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose
  )
  out <- tfce$out
  summary_fields <- merge_tfce_summary(corrected, tfce)

  finish_residuals(out, result_path, save_residuals, verbose = verbose)

  write_model_summary(
    paste0(result_path, ".model.summary.yml"),
    fields = list(
      model = model_desc,
      model_type = 'linear mixed model (closed form)',
      random_intercept = parts$group,
      n_groups = model_template$n_groups,
      n_datasets = m,
      n_observations = n_obs,
      n_observations_effective = n_obs_effective,
      residual_df = as.integer(model_template$df_test),
      REML = REML,
      weights = weights_desc,
      standard_errors = if (is.null(weights)) {
        'model-based'
      } else {
        paste0('cluster-robust (CR1, by ', parts$group, ')')
      },
      lambda_search = summarize_lambda_search(model_template$lambda_search),
      n_vertices = as.integer(count_vertices(fs_template)),
      n_vertices_effective = length(good_verts),
      # What was actually applied, which can differ from what was asked
      # for when a cluster method had no simulation table available
      multiple_testing_correction = corrected$mtc,
      model_fit = model_fit_summary,
      results = summary_fields$results,
      cluster_correction = summary_fields$cluster_correction
    ),
    pipeline = "run_vw_fastlmm",
    seed = seed,
    start_time = run$start_time
  )

  vw_message("Done! :)", type = 'step', verbose = verbose)

  return(out)
}
