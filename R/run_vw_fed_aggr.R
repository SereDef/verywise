# =============================================================================
# run_vw_fed_aggr(): aggregation step of the federated analysis; combines the
# site payloads into a vertex-wise random-intercept model.
#
# Exported:
#   run_vw_fed_aggr()
# =============================================================================

#' @title Run federated aggregation for vertex-wise distributed LMM
#' 
#' @description
#' Performs the aggregation step of a privacy-preserving federated linear mixed
#' model (LMM) on vertex-wise neuroimaging data. This function never sees raw
#' participant data — it operates entirely on pre-computed sufficient statistics
#' (site payloads) uploaded by each site. It fits a random-intercept LMM with a
#' single shared variance component ratio \eqn{\lambda = \sigma_b^2 / \sigma_\varepsilon^2},
#' selected via a 1-D profile likelihood grid search (rather than iterative
#' site communication).
#'
#' @details
#' **Model structure.** The covariance matrix is assumed to follow
#' \deqn{V = \sigma_\varepsilon^2 (I + \lambda Z Z^\top)}
#' where \eqn{Z} is a block-diagonal indicator of site membership. Under this
#' structure, the Sherman–Morrison–Woodbury identity reduces the \eqn{N \times N}
#' inverse to site-level rank-1 updates, making the algorithm \eqn{O(K p^2)}
#' rather than \eqn{O(N^3)}.
#'
#' **Grid search.** For each candidate \eqn{\lambda}, the function reconstructs
#' the global Hessian \eqn{A(\lambda) = X^\top V^{-1} X} and its Cholesky factor,
#' then computes the profile (RE)ML log-likelihood per vertex in chunks. The
#' \eqn{\lambda} that maximises the log-likelihood is selected independently for
#' each vertex, and then **refined off the grid**: the winner is bracketed
#' between its two neighbours and the bracket narrowed. Without this step the
#' variance components carry the discretisation error of the grid, which is
#' what happened before version 1.3.10.
#'
#' **Tuning the variance-ratio search.** The defaults need no attention in
#' normal use. \code{lambda_search} groups the three knobs that change them:
#'
#' \preformatted{
#' # Grid only, no refinement (the behaviour before version 1.3.10)
#' lambda_search = lambda_search_control(n_refine_rounds = 0)
#'
#' # A plain named list works too, and is completed with the defaults
#' lambda_search = list(grid = seq(0, 5, by = 0.01))
#' }
#'
#' \code{grid} is the coarse pass that locates the optimum; \code{n_refine} is
#' how many points each refinement round places inside the winning bracket, and
#' \code{n_refine_rounds} how many times that narrowing repeats. Precision is
#' multiplicative in the rounds while the cost is only additive, which is why
#' both are exposed rather than one. See \code{\link{lambda_search_control}}.
#'
#' Note that this is the *same* search \code{\link{run_vw_fastlmm}} uses, only
#' grouped by site rather than by participant, so the two pipelines take the
#' same \code{lambda_search} settings and agree to machine precision on
#' equivalent data.
#'
#' **Why \code{ridge} and \code{chol_tol} are separate arguments.** They are not
#' part of \code{lambda_search} because they govern the Cholesky factorisation
#' of \eqn{A(\lambda)} at a *given* \eqn{\lambda}, which also happens where
#' nothing is being searched for (the final refit at the chosen \eqn{\lambda}).
#' They describe the conditioning of the pooled design matrix, not the search.
#' They matter more here than elsewhere: the aggregator only ever sees
#' \eqn{X^\top X} summed over sites, so near-collinearity cannot be inspected
#' directly and has to be handled numerically.
#'
#' **Chunked processing.** Vertices are processed in chunks of size
#' \code{chunk_size} to keep memory usage bounded regardless of surface
#' resolution. Results are written directly to memory-mapped \pkg{bigstatsr}
#' FBM files on disk.
#'
#' **Multiple testing correction** \code{"fdr"} needs nothing but the p-values, which are computed here, so it
#' always works. Cluster-wise correction (\code{"mcz"}, \code{"rft"}) instead
#' needs the smoothness of the model residuals, which \code{mris_fwhm}
#' estimates from a residual surface map. No such map exists anywhere in the
#' federated design: the sites only ever compute per-vertex summary
#' statistics (see \code{\link{run_vw_fed_local}}), so the model is never
#' fitted where the data lives and residuals are never formed. The aggregator,
#' in turn, has the fitted model but not the individual-level data it would
#' need to residualise.
#'
#' Smoothness is also not recoverable from the payload even in principle: it
#' describes how residuals co-vary between *neighbouring vertices*, and the
#' per-vertex sufficient statistics are computed independently at each vertex,
#' which discards exactly that spatial structure.
#'
#' It can, however, be supplied from outside, which is what \code{fwhm} is
#' for. The smoothness is a single scalar, so passing it across the privacy
#' boundary discloses essentially nothing (considerably less than
#' \code{\link{run_vw_meta}}, which exchanges whole coefficient maps). Once it
#' is known, everything else cluster correction needs is already here, since
#' the aggregator holds the p-value maps.
#'
#' A reasonable value is the (df-weighted) average of per-site estimates,
#' obtained by running each site's own data through \code{\link{run_vw_lmm}} or
#' \code{\link{run_vw_fastlmm}} and reading the \code{<hemi>.<measure>.fwhm.dat}
#' each writes. Note that a single global \code{fwhm} assumes spatial
#' stationarity, which is an assumption \code{"mcz"} and \code{"rft"} already
#' make.
#'
#' \code{"tfce"} stays unavailable regardless: it needs a permutation null,
#' which means refitting the model under many relabellings of data the
#' aggregator does not have.
#'
#' @param site_names Character vector of site identifiers. Each site must have a
#'   corresponding \code{<site>.tar.gz} archive in \code{inpt_dir}.
#' @param formula A two-sided \code{\link[stats]{formula}} specifying the fixed
#'   effects. The LHS names the surface measure (e.g. \code{thickness ~ age + sex}).
#' @param inpt_dir Character. Directory containing the site payload archives.
#' @param outp_dir Character or \code{NULL}. Directory for output FBM backing
#'   files. Defaults to \code{inpt_dir} if \code{NULL}.
#' @param hemi Character. Hemisphere: \code{"lh"} (default) or \code{"rh"}.
#' @param fs_template Character. FreeSurfer template surface used for the cortical
#'   mask (e.g. \code{"fsaverage"}, \code{"fsaverage5"}). Default: \code{"fsaverage"}.
#' @param seed Integer. Random seed passed to the parallel backend for
#'   reproducibility. Default: \code{3108}.
#' @param n_cores Integer. Number of parallel workers. \code{1} (default) runs
#'   sequentially; values \code{> 1} use \pkg{doParallel}. 
#' @param chunk_size Integer. Number of vertices processed per parallel job.
#'   Larger values are faster but use more memory. Default: \code{1000}.
#' @param REML Logical. If \code{TRUE} (default), use restricted maximum
#'   likelihood (REML); otherwise use ML.
#' @param mtc Character vector: multiple testing correction strategy.
#'   \code{"fdr"} (the default) always works. \code{"mcz"} and \code{"rft"}
#'   additionally require \code{fwhm}, see Details. \code{"tfce"} is never
#'   available here.
#' @param fwhm Numeric or \code{NULL}. Smoothness of the model residuals, in
#'   mm, in \[1, 30\]. The aggregator cannot estimate this itself (see
#'   Details), so it has to be supplied to use \code{mtc = "mcz"} or
#'   \code{"rft"}. \code{NULL} (the default) means no smoothness is available,
#'   and only \code{"fdr"} can run.
#' @param FS_HOME Character string: the FreeSurfer home directory. Only needed
#'   for cluster-wise correction. Defaults to the \code{FREESURFER_HOME}
#'   environment variable.
#' @param mcz_thr Numeric cluster-forming threshold, expressed as
#'   \eqn{-10 \times \log_{10}(p)}. See \code{\link{run_vw_fastlmm}}.
#' @param cwp_thr Numeric cluster-wise p-value threshold, in \[0, 0.05\].
#' @param save_optional_cluster_info Logical, see \code{\link{compute_clusters}}.
#' @param lambda_search Settings for the variance-ratio
#'   (\eqn{\lambda = \tau^2/\sigma^2}) search: a \code{\link{lambda_search_control}}
#'   object, a named \code{list} of its arguments (\code{grid},
#'   \code{n_refine}, \code{n_refine_rounds}), or \code{NULL} (default) for
#'   the defaults. See Details.
#' @param chol_tol Numeric. Minimum diagonal pivot in the Cholesky factor below
#'   which a \eqn{\lambda} value is rejected as numerically singular.
#'   Default: \code{1e-12}.
#' @param ridge Numeric. Ridge penalty added to the diagonal of \eqn{A(\lambda)}
#'   before factorisation. Use a small positive value (e.g. \code{1e-6}) when
#'   predictors are near-collinear. Default: \code{0} (no regularisation).
#' @param verbose Logical. Whether to print progress messages. Default: \code{TRUE}.
#'
#' @return A named list of four \code{\link[bigstatsr]{FBM}} objects. Columns
#'   are vertices throughout.
#' \describe{
#'   \item{\code{coef}}{\eqn{p \times V} matrix of fixed-effect estimates \eqn{\hat\beta}.}
#'   \item{\code{se}}{\eqn{p \times V} matrix of standard errors.}
#'   \item{\code{p}}{\eqn{p \times V} matrix of two-sided p-values (t-distribution, \code{df} degrees of freedom).}
#'   \item{\code{mfit}}{Fit statistics, one row per entry of
#'     \code{FASTLMM_FIT_STATS}: the variance ratio \eqn{\hat\lambda}, the ICC,
#'     \eqn{\hat\sigma^2_\varepsilon}, \eqn{\hat\tau^2} and the AIC. The same
#'     five statistics \code{\link{run_vw_fastlmm}} reports.}
#' }
#'   Plus one container per cluster-wise correction that ran, when \code{mtc}
#'   requests one and \code{fwhm} is supplied.
#'   The maps are also written as \code{.mgh} files in \code{outp_dir},
#'   alongside \code{<hemi>.<measure>.model.summary.yml}.
#'
#' @seealso \code{\link{fit_chunk_fed}}, \code{\link{decompress_site_payloads}},
#'   \code{\link{compute_loglik}}
#' 
#' @author Serena Defina, 2026.
#' 
#' @export
#' 
run_vw_fed_aggr <- function(
  site_names,  
  formula,
  inpt_dir,
  outp_dir = NULL,
  # Brain data processing
  hemi = c("lh", "rh"), 
  fs_template = "fsaverage",
  # Reproducibility and parallel processing
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  # Modeling
  REML = TRUE,
  mtc = 'fdr',
  # Multiple testing correction. `fwhm` cannot be estimated here, see Details
  fwhm = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  mcz_thr = 30,
  cwp_thr = 0.025,
  save_optional_cluster_info = FALSE,
  lambda_search = NULL,
  chol_tol = 1e-12,
  ridge = 0,
  verbose = TRUE) {
  
  vw_init_message('Distributed linear mixed model (step 2: aggregate)', verbose = verbose)
  
  # Check user input ===========================================================

  hemi <- match.arg(hemi)
  measure <- check_formula(formula)
  model_desc <- paste(as.character(formula)[c(1,3)], collapse = ' ') # Only lhs

  vw_message('* Outcome: {.val2 {get_outcome_name(hemi, measure)}}', verbose = verbose)
  vw_message('* Model:   {.val2 {model_desc}}', verbose = verbose)

  outp_dir <- outp_dir %||% inpt_dir
  ensure_dir(outp_dir, create_if_not = TRUE)

  vw_message(' ', verbose = verbose)
  if (verbose) cli::cli_progress_step('Load site payloads', spinner=TRUE)

  start.time <- Sys.time()

  site_payloads <- decompress_site_payloads(site_names, inpt_dir, hemi, measure)

  K <- length(site_names) # Number of sites
  N <- sum(site_payloads$n_obs) # Total N
  p <- length(site_payloads$terms) # Number of terms

  df <- if (REML) (N - p) else N

  if (verbose) cli::cli_process_done()
  
  # Display some info:
  payloads_summary <- as.data.frame(site_payloads[
    c('n_obs', 'fs_template', 'n_good_vx', 'verywise_version', 'date_created')])
  
  cli::cli_verbatim(paste(utils::capture.output(print(payloads_summary)), collapse = "\n"))

  vw_message(c("i" = "Combined N = {.val {N}} (across {.val2 {K}} sites)."), 
    verbose = verbose)
  
   # Numeric input
  if (verbose) cli::cli_progress_step('Check settings and prepare environment', spinner=TRUE)

  # Rejects `"tfce"` with the reason registered for this pipeline in
  # `MTC_TFCE_SUPPORT` ("nodata": nothing to permute, not "too slow")
  mtc <- check_mtc(mtc, call_fn = "run_vw_fed_aggr")

  # Cluster-wise correction is possible, but only with a smoothness estimate
  # from outside: no residual map exists anywhere in the federated design, so
  # there is nothing here to estimate one from. See Details.
  if (any(MTC_CLUSTER_METHODS %in% mtc) && is.null(fwhm)) {
    vw_error(c(
      "x" = "{.or {.val {intersect(MTC_CLUSTER_METHODS, mtc)}}} needs
             {.arg fwhm} in {.fn run_vw_fed_aggr}.",
      "i" = "Cluster-wise correction needs the smoothness of the model
             residuals. No site ever fits a model locally, so the residuals
             {.code mris_fwhm} would measure are never computed anywhere, and
             the aggregator only receives per-vertex summary statistics.",
      ">" = "Pass {.arg fwhm} directly (the smoothness is a single scalar, so
             it discloses essentially nothing), or use
             {.code mtc = \"fdr\"}."))
  }

  n_cores <- check_common_args(seed = seed, chunk_size = chunk_size,
    n_cores = n_cores, mtc = mtc, fwhm = fwhm, mcz_thr = mcz_thr,
    cwp_thr = cwp_thr, FS_HOME = FS_HOME, verbose = verbose)

  old_opts <- prepare_session(seed)
  on.exit(options(old_opts), add = TRUE)

  if (verbose) cli::cli_process_done()

  # ==== Let's get started ======================================================
  vw_message("Local summary stats aggregation", type='step', verbose = verbose)

  if (verbose) cli::cli_progress_step(
    'Aggregate "static" (i.e. not vertex-dependent) site stats', spinner=TRUE)

  # Auto grid: wide but not absurd; assumes lambda mostly in [1e-6, 1e2]
  lambda_search <- check_lambda_search(lambda_search)
  lambda_grid <- lambda_search$grid

  # Profile lambda (static): w(λ), A(λ), and the log-determinants.
  #
  # This is exactly the same algebra `run_vw_fastlmm()` uses, where the groups
  # are participants rather than sites, so it lives in one place
  # (`compute_lambda_profile()`) and is adapted to here. The federated payload
  # arrives as one entry per site, which only has to be assembled into the
  # p x K matrix of group sums and the pooled cross-product:
  #
  #   sum_k (X_k'X_k - w_k (X_k'1)(1'X_k))  =  X'X - G diag(w) G'
  #
  G_sites <- do.call(cbind, site_payloads$X1)          # p x K
  XtX_all <- Reduce("+", site_payloads$XtX)            # p x p

  lambda_prof <- Filter(Negate(is.null), lapply(lambda_grid, function(lambda) {
    compute_lambda_profile(lambda,
                            XtX = XtX_all,
                            G = G_sites,
                            n_per_group = site_payloads$n_obs,
                            ridge = ridge,
                            chol_tol = chol_tol)
  }))

  # TODO: if all grid points fail (e.g., due to highly collinear predictors or insufficient data), 
  # return an edge-case result?
  if (length(lambda_prof) == 0) vw_error('Aggregate design matrix is not positive-definite under any lambda assumption.')
  
  if (verbose) cli::cli_progress_done()
  
  # Cortical mask
  is_cortex <- mask_cortex(hemi = hemi, fs_template = fs_template)

  # Additionally check that there are no vertices that have mean 0 across all sites
  problem_verts <- Reduce("&", lapply(site_payloads$psumsY, flag_cols_with_zero)) # or "|" for any site?

  good_verts <- which(!problem_verts & is_cortex); rm(problem_verts)

  # Number of vertices
  vw_n <- length(is_cortex); rm(is_cortex)

  # Prepare chunk sequence =====================================================

  chunk_seq <- make_chunk_sequence(good_verts, chunk_size = chunk_size)
  
  # Prepare FBM output =========================================================

  result_path <- file.path(outp_dir, paste(hemi, measure, sep = "."))

  # Temporary output matrices
  res_bk_names <- c("coef", "se", "p", "mfit")
  res_bk_paths <- build_output_bks(result_path, res_bk_names = res_bk_names,
                                   verbose = verbose)

  fbm_precision <- "float" # single precision – 32 bits

  # Coefficients and SEs start missing (as in every other pipeline), so that
  # vertices that were never fitted are distinguishable from a 0 estimate
  c_vw <- bigstatsr::FBM(p, vw_n, init = NA_real_, type = fbm_precision,
                         backingfile = res_bk_paths["coef"])  # Coefficients
  s_vw <- bigstatsr::FBM(p, vw_n, init = NA_real_, type = fbm_precision,
                         backingfile = res_bk_paths["se"])    # Standard errors
  p_vw <- bigstatsr::FBM(p, vw_n, init = 1, type = fbm_precision,
                         backingfile = res_bk_paths["p"])     # P values
  v_vw <- bigstatsr::FBM(length(FASTLMM_FIT_STATS), vw_n, init = NA_real_,
                         type = fbm_precision,
                         backingfile = res_bk_paths["mfit"]) # variance components
  
  

  # Parallel analyses ==========================================================
  if (verbose) {
    cli::cli_progress_step('Aggregate vertex-dependent site stats... this may take some time', 
    spinner=TRUE)
  }

  with_parallel(n_cores = n_cores, 
    seed = seed,
    verbose = verbose, 
    expr = {
      foreach::foreach(chunk = chunk_seq, 
        .packages = c("bigstatsr"), 
        .export = c("fit_chunk_fed")
    ) %dopar% { # Only parallel if n_cores > 1

      # Progress updates
      # progress_tracker <- init_progress_tracker(chunk, chunk_seq, verbose=TRUE)

      actual_chunk_size <- length(chunk)

      XtY_chunk <- lapply(site_payloads$XtY, function(mat) mat[, chunk]) # K: p x chunk
      sumY_chunk <- lapply(site_payloads$psumsY, function(mat) mat[1, chunk]) # 1tY
      YtY_chunk <- lapply(site_payloads$psumsY, function(mat) mat[2, chunk]) # sum sq Y

      chunk_stats <- fit_chunk_fed(lambda_prof = lambda_prof,
                              X1 = site_payloads$X1,
                              XtY = XtY_chunk,
                              sumY = sumY_chunk,
                              YtY = YtY_chunk,
                              n_terms = p,
                              chunk_size = actual_chunk_size,
                              n_sites = K,
                              REML = REML, df = df,
                              # Let the solver refine the variance ratio off
                              # the grid, rather than being limited to it
                              XtX = XtX_all,
                              n_per_group = site_payloads$n_obs,
                              n_refine = lambda_search$n_refine,
                              n_refine_rounds = lambda_search$n_refine_rounds,
                              ridge = ridge, chol_tol = chol_tol)
      
      # # Write results to their respective FBM
      c_vw[, chunk] <- chunk_stats$coef
      s_vw[, chunk] <- chunk_stats$se
      p_vw[, chunk] <- chunk_stats$pval
      v_vw[, chunk] <- chunk_stats$mfit

    } 
  })
  
  if (verbose) cli::cli_progress_done()

  # Post-processing ============================================================
  vw_message("Post-processing", type = 'step', verbose = verbose)

  out <- list(coef = c_vw, se = s_vw, p = p_vw, mfit = v_vw)

  # Save model statistics as .mgh, plus whatever extra map `mtc` asks for
  result_bk <- convert_to_mgh(out, result_path,
                 fixed_terms = site_payloads$terms,
                 mfit_names = FASTLMM_FIT_STATS,
                 stat_names = c(names(out), get_pval_transforms(mtc)),
                 verbose = verbose)
  on.exit(remove_files(result_bk), add = TRUE)

  model_fit_summary <- summarize_fastlmm_fit(fitstats = out$mfit,
                                                verbose = verbose)

  # Cluster-wise correction ====================================================
  # As in `run_vw_meta()`, there are no residuals to estimate the smoothness
  # from, so `fwhm` is supplied by the caller rather than estimated here (see
  # Details). `good_verts` is therefore not needed, and `mask` is left `NULL`
  # so that `mri_surfcluster` falls back to `--cortex`.
  corrected <- correct_and_summarize(out = out,
    mtc = mtc,
    result_path = result_path,
    outp_dir = outp_dir,
    term_names = site_payloads$terms,
    stack_paths = paste0(result_path, ".stack", seq_along(site_payloads$terms)),
    hemi = hemi,
    fs_template = fs_template,
    n_verts = vw_n,
    fwhm = fwhm,
    FS_HOME = FS_HOME,
    mcz_thr = mcz_thr,
    cwp_thr = cwp_thr,
    save_optional_cluster_info = save_optional_cluster_info,
    mask = NULL,
    verbose = verbose)

  out <- corrected$out
  mtc <- corrected$mtc

  on.exit(remove_files(corrected$files_to_remove), add = TRUE)

  model_res_summary <- corrected$results

  end.time <- Sys.time()

  # A record of the run, as every other pipeline writes. It matters more here
  # than elsewhere: the aggregator is the only place where who contributed what
  # is known, and the per-site payloads are usually discarded afterwards.
  yaml::write_yaml(
    list(
      'model' = model_desc,
      'model_type' = 'distributed linear mixed model',
      'random_intercept' = 'site',
      'n_sites' = K,
      'sites' = as.list(stats::setNames(as.integer(site_payloads$n_obs),
                                        site_names)),
      'n_observations' = as.integer(N),
      'residual_df' = as.integer(df),
      'REML' = REML,
      'lambda_search' = c(summarize_lambda_search(lambda_search),
                          list('n_grid_usable' = length(lambda_prof))),
      'n_vertices' = as.integer(count_vertices(fs_template)),
      'n_vertices_effective' = length(good_verts),
      'multiple_testing_correction' = mtc,
      # The smoothness was supplied, not estimated here, so record it as such:
      # a reader cannot tell from the payloads where it came from
      'cluster_correction' = corrected$cluster_correction,
      'fwhm_source' = if (is.null(fwhm)) 'not applicable' else 'supplied by caller',
      'model_fit' = model_fit_summary,
      'results' = model_res_summary,
      # Each site reports the version it ran, so a mismatch stays visible after
      # the payloads are gone
      'site_verywise_version' = as.list(site_payloads$verywise_version),
      'site_date_created' = as.list(site_payloads$date_created),
      'random_seed' = as.integer(seed),
      'date' = as.character(Sys.Date()),
      'computation_time_min' = difftime(end.time, start.time, units = "mins"),
      'verywise_version' = as.character(utils::packageVersion('verywise'))),
    file = paste0(result_path, ".model.summary.yml"), column.major = FALSE)

  vw_message("Done! :)", type = 'step', verbose = verbose)

  out
}
