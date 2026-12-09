# verywise 1.4.0

This release renames several functions and arguments to follow one naming
convention (verb_object, `vw_` only for exported vertex-wise tools), so some
code written for 1.3.x needs updating: see "Breaking changes".

**Brain as exposure in `run_vw_lm()`:**

* The brain measure can now be a **predictor** rather than the outcome, e.g. `run_vw_lm(bmi ~ vw_thickness + age + sex, ...)`, including interactions (`bmi ~ vw_thickness * sex + age`). It is detected from the formula: a `vw_` variable on the right-hand side.
* It is still solved in closed form and vectorised over vertices (Frisch-Waugh-Lovell: the covariates are projected out once, then each vertex needs only the brain columns residualised on them), so it runs at the same speed as the brain-as-outcome models and gives exactly the `stats::lm()` results at each vertex. Multiple imputation (of the outcome and covariates), weights and `save_cov` are supported.
* The brain must enter the formula linearly: `log()`, `poly()`, `I(x^2)`, `scale()` and other transformations are rejected with an informative error. Vertices where the brain is constant or collinear with the covariates are skipped and logged.
* For the cluster-wise corrections, the smoothness is estimated from the brain data residualised on the covariates (which is what drives the smoothness of the statistic maps), and that is what `resid` / `save_residuals` hold in this mode. `mtc = "tfce"` is supported for the brain term in models without brain interactions.
* The other pipelines still require the brain to be the outcome, and say so.

**Weights and robust standard errors:**

* `run_vw_lm()` gains `se_type = "robust"` (HC1 sandwich standard errors) and `se_cluster` (cluster-robust CR1, with `G - 1` test degrees of freedom), for both brain roles and pooled with Rubin's rules. Use them with sampling or inverse probability weights, whose model-based standard errors are wrong, and, with visit-level weights in repeated measures, to get the weighted estimating equations of Robins, Rotnitzky & Zhao (1995). Not available with `mtc = "tfce"`.
* `run_vw_fastlmm()` gains `weights`: participant-level weights (e.g. inverse probability of participation), fitted by weighted pseudo-likelihood (`REML = FALSE`) with cluster-robust standard errors; it matches `WeMix::mix()` with level-2 weights. Weights must be constant within participants; TFCE and the AIC are not available with weights.
* `run_vw_lmm()`, `run_vw_slowlmm()`, `run_voxw_lmm()`: the documentation now states that `lme4` weights are precision weights, not inverse probability weights, and points to the two estimators above.
* New article, "Weights, selection and dropout", on when weights are needed and which estimator suits which kind of weight.

**Statistical changes (from a review of the methods; results can change):**

* `run_vw_lmm()`, `run_vw_slowlmm()`, `run_voxw_lmm()`: p-values now use the Wald *t*-test with the model's residual degrees of freedom (`df.residual()`), with the Barnard-Rubin adjustment under multiple imputation, exactly as `mice::pool()`. They used the normal approximation (*t*-as-*z*), which is anti-conservative in small samples and ignored the Rubin degrees of freedom.
* `run_vw_lmm()` and `run_voxw_lmm()` now honour all of `lmm_control` (e.g. `optCtrl`, `checkConv`): the per-vertex refit used the `lme4` defaults instead. The refit is also faster: the model is set up once per worker and only the outcome is swapped at each vertex.
* `run_vw_fastlmm()` with `REML = FALSE` and `run_vw_fed_aggr()` with ML test with `n - p` degrees of freedom (they used `n`).
* Mixed-model pipelines estimate the smoothness for cluster-wise correction from marginal residuals (`y - X beta`), as the statistic of between-subject terms is driven by the subject-level deviations too. Conditional residuals underestimated the smoothness, which made `"mcz"` and `"rft"` anti-conservative for between-subject terms. `save_residuals` saves the marginal residuals.
* `mtc = "fdr"`: Benjamini-Hochberg is applied over the vertices of the template's cortex mask (per hemisphere), so the number of tests is the same across models and samples. Vertices outside the cortex are written as q = 1.
* `tfce_control()` and `vw_tfce_threshold()`: the default `p` is now 0.025 (Bonferroni over the two hemispheres, as `cwp_thr`).
* TFCE: the integration step is now set per map (its maximum divided by `n_steps`, as in PALM), for the observed and every permuted map, which makes the permutation test exact. `vw_tfce()` gains `dh = NULL` to do the same.
* `run_vw_lmm()`, `run_vw_slowlmm()`: R² and ICC with random slopes now follow Johnson (2014), averaging the random-effect variance over the observations (they were only correct for random intercepts).
* The documentation of every pipeline was checked against the code and the literature, e.g. on random field theory, Greve & Fischl's (2018) safe cluster-forming thresholds per measure, the brain-as-exposure smoothness, and the documented order of the model fit statistics.

**Breaking changes:**

* Exported functions renamed (the old names are removed):
  `load.mgh()` -> `load_mgh()`,
  `significant_cluster_stats()` -> `extract_cluster_stats()`,
  `vw_lambda_search()` -> `lambda_search_control()`,
  `vw_mesh_edges()` -> `get_mesh_edges()`,
  `vw_summarize_outp_dir()` -> `summarize_results()`,
  `vw_tfce_control()` -> `tfce_control()`.
* No longer exported, as they are internal building blocks of the pipelines:
  `chunk_lm()`, `convert_to_mgh()`, `fbm2mgh()`, `load_and_mask_coef()`,
  `load_pheno_file()`, `outcome_name()`, `precompile_lm()`, `refit_lmm()`,
  `single_lmm()`, `vw_message()`, `vw_pool()`, `vw_pool_fast()`,
  `vw_tfce_dh()`.
* `as_mgh()` and `write_mgh()` are now exported, to go with `load_mgh()`.
* `build_supersubject()` and `subset_supersubject()`: `error_cutoff` is
  renamed `tolerate_surf_not_found`, as in the `run_*` functions.
* `run_voxw_lmm()`: `lmm_control` now defaults to
  `lme4::lmerControl(calc.derivs = FALSE)` and comes before `REML`, as in
  `run_vw_lmm()` and `run_vw_slowlmm()`.
* `run_vw_slowlmm()`: `save_residuals = TRUE` now keeps the residual matrix
  (file-backed, with its `.rds` file) instead of the `residuals.mgh` map, as in
  `run_vw_lmm()`.

**Bug fixes:**

* TFCE cluster maps (`*.tfce.sig.ocn.mgh`, new in 1.3.10) stored their
  integer cluster labels as raw bits in a float file, so they read back as tiny
  values (about 1e-45) instead of 1, 2, ... Which vertices belong to a cluster
  was unaffected (so were plots, which mask on non-zero values, and the cluster
  tables), but the labels could not be used.
* TFCE permutations depended on the random number state left by earlier
  parallel steps, so results changed with `n_cores`. They are now drawn from a
  fixed seed per term.
* `run_vw_fastlmm(mtc = "tfce", n_cores > 1)` failed, because the backing files
  of the result matrices were removed too early.
* Numbers in messages now respect the requested number of digits, and the
  25/50/75% progress milestones are logged again.
* `build_supersubject()`: the entries written to `issues.log` during one build
  no longer overwrite each other. Error messages now name the actual log file.
* `extract_cluster_stats()` finds the cluster map of any `mtc` strategy and the
  super-subject at any template resolution (it assumed `"mcz"` and
  `fsaverage`).
* `imp2list()`: lists of matrices failed the column-name check.
* `compress_local()` only archives the files of the requested site.
* `run_voxw_lmm()` ignored `apply_mask` and `save_residuals`, and did not
  restore the session options on exit.
* `run_vw_fed_aggr()`: `outp_dir = NULL` now resolves to `inpt_dir` as
  documented; vertices that could not be fitted are `NA` rather than 0; and
  p-values are computed as in `run_vw_fastlmm()`, so they are never exactly 0
  in the output maps.
* `run_vw_fed_local()` ignored `apply_cortical_mask`.
* `run_vw_meta()` wrote its progress file outside `outp_dir`.
* FreeSurfer calls work when `/bin/sh` is `dash` (Debian/Ubuntu and many HPC
  nodes) and with paths that contain spaces; a missing `FREESURFER_HOME` gives
  an informative error.
* The `bigstatsr` fork setting is applied in non-interactive sessions too (e.g.
  SLURM batch jobs).

**Other updates:**

* Error and warning messages are clearer and say how to fix the problem (e.g.
  listing the valid brain surface measures).
* The documentation of `lmm_control` and the performance-tips article now
  state the actual default (`calc.derivs = FALSE`).
* The articles are now Quarto documents with a shared bibliography and
  citations that show the reference on hover.

# verywise 1.3.10

**New multiple testing correction:**

* **`mtc` now accepts several strategies at once**, e.g. `mtc = c("mcz", "rft")`. Each writes its own output maps, so corrections can be compared without re-running the analysis. The default is unchanged (`"mcz"`), and single strings keep working.
* **`mtc = "rft"`**: cluster-wise correction based on Gaussian random field theory, via `mri_surfcluster --fwhm`. Unlike `"mcz"`, it needs no pre-computed Monte Carlo simulation tables, so cluster-wise correction now works at every `fs_template` (`fsaverage3`-`fsaverage6`), not just `fsaverage`. `mtc = "mcz"` falls back to `"rft"` at a lower-resolution templates. Outputs a is stored in `<hemi>.<measure>.stack<i>.grf.th30.abs.sig.mgh`
* `mcz_thr` is now documented as the *cluster-forming* threshold, since both `"mcz"` and `"rft"` use it. For `"rft"` any value in \[10, 50\] is accepted, as it is passed straight to `--thmin`; `"mcz"` is still restricted to the thresholds FreeSurfer ships tables for.
* **`mtc = "tfce"`** (threshold-free cluster enhancement) is available for `run_vw_lm()` and `run_vw_fastlmm()` (see below). Unlike the cluster-wise methods it needs no cluster-forming threshold, controls the FWE rate at the vertex level, and builds its null by permuting data instead of assuming a Gaussian random field. Configured with `vw_tfce_control()`, e.g. `mtc = c("mcz", "tfce"), tfce_control = vw_tfce_control(terms = "wisdom")`. 
* `plot_vw_map()` and friends accept `threshold = "cws_mcz"` and `"cws_rft"` to pick a specific cluster-wise method; plain `"cws"` uses whichever cluster map is present. They also accept `threshold = "tfce < 0.05"` and `"maxt < 0.05"`, reading the permutation-based family-wise error maps. 
* `vw_tfce_threshold()` re-thresholds a TFCE result at a different FWE rate from the saved permutation null, without refitting or re-permuting.
* TFCE also writes a max-statistic vertex-wise FWE map (`*.maxt_p.mgh`) from the same permutations: no cluster assumptions at all, but less sensitive to spatially extended effects.
* Other building blocks are exported and usable: `vw_mesh_edges()` (vertex adjacency of a FreeSurfer template, cached per machine), `vw_clusters()` (connected components on a surface), `vw_tfce()` and `vw_tfce_dh()`.
* `freesurferformats` and `igraph` added to `Suggests`. They are only needed for TFCE, and only when the mesh is not `fsaverage3` (shipped with `verywise`).

**New pipeline: `run_vw_fastlmm()`** 

* Fits simpler vertex-wise linear mixed model with (*one random intercept*) in closed form, vectorized over vertices, instead of calling `lme4::lmer()`. Less flexible, and approximation-based but **~40x faster** than `run_vw_lmm()`. This is also the only mixed-model pipeline that **supports `mtc = "tfce"`** via restricted (block) permutation. 

**`run_vw_fed_aggr()` updates:**

* `run_vw_fed_aggr()` gains off-grid refinement and a `*.model.summary.yml` output. The variance-ratio search is now one shared function used by both `run_vw_fastlmm()` and the federated aggregator, so the two agree to machine precision on equivalent data, and both report the same five fit statistics (`lambda`, `icc`, `sigma2`, `tau2`, `aic`).
* `run_vw_fed_aggr()` accepts an `fwhm` argument, enabling cluster-wise correction (with `mtc = "mcz"` and FreeSurfer available). `mtc = "fdr"` is still the default.

* `vw_lambda_search()` groups the settings of that search into a single `lambda_search` argument of `run_vw_fastlmm()` and `run_vw_fed_aggr()`: the coarse `grid`, plus `n_refine` and `n_refine_rounds` for the off-grid refinement. A plain named list of any subset also works, completed with the defaults, e.g. `lambda_search = list(n_refine_rounds = 0)` for grid-only selection (the previous federated behaviour). These settings used are recorded in the model summary.
* `run_vw_lmm2()` is renamed `run_vw_slowlmm()`.

**Bug fixes**: 

* `cwp_thr` is validated as a range rather than a choice of two values: anything in \[0, 0.05\] is accepted (`0.05` is the conventional maximum, `0.025` the default for two hemispheres, and stricter values are fine). `0` reports every cluster unpruned.
* a failed `mris_fwhm` call errored with "object 'fwhm' not found" instead of returning `NA`, because `estimate_fwhm()` assigned inside `tryCatch()` rather than from it. A missing or unreadable smoothness estimate now reports what went wrong.
* The Monte Carlo table lookup now *rounds* the smoothness instead of truncating it, so a FWHM of 10.9 uses the `fwhm11` table rather than `fwhm10`. Only affects non-integer estimates, i.e. `run_vw_meta()`.
* `mtc = "fdr"` corrects each term separately, instead of ranking all model terms together. (Thanks to Matic for pointing that out!)

**Other updates**:

* **Compatibility with lme4 >= 2.1-0.**  lme4 2.1-0 stopped copying `weights` from the calling frame into the environment of the model formula. This affected (weighted and unweighted) fits `run_vw_slowlmm()` (via `single_lmm()`). `weights` is now bound in a child of the formula's environment, which works on both old and new lme4.
* `findbars()` and `nobars()` are now called from `reformulas`, rather than through `lme4`'s re-export. Added to `Imports`, but it installs with `lme4` already, so this is not a new package.

# verywise 1.3.9

* **We've got linear models!** The new `run_vw_lm()` fits a vertex-wise *single-level* linear model. See `vignette("08-run-vw-lm")`.
* `run_vw_lm()` takes a `pvalue_method` argument: p-values use the *exact* residual degrees of freedom by default (`"t"`), with the Barnard-Rubin adjustment when pooling imputed datasets, or the `"t-as-z"` normal approximation used elsewhere in `verywise`.
* The `<hemi>.<measure>.model.summary.yml` output now records the observation `weights` used in the fit (their source, and their effective sum and range). Added to `run_vw_lm()`, `run_vw_lmm()`, `run_vw_lmm2()` and `run_voxw_lmm()`.
* `single_lmm()` gained a `cov_eff` argument, so its output now has the same shape as `refit_lmm()`.
* `verbose = FALSE` now also silences the model estimates summary.
* Fixed `plot_vw_surf()` and friends erroring out when no local FreeSurfer installation is available: the nilearn ROI atlas fallback is only used at the resolution it exists at (`fsaverage5`), and is no longer loaded when no ROI outline was requested.

# verywise 1.3.8

* Users can now specify `save_cov` argument to save the vertex-wise covariance between two beta estimates. This is useful for plotting and probing interactions.
* Added a `<hemi>.<measure>.model.summary.yml` output for quickly inspecting results and model details that were previously only available in the log. 
* Included more flexible cut-off logic to inspect difference maps
* `se` of non-fitted models are now set to NA for consistency with beta values. 

# verywise 1.3.7

# verywise 1.3.3

# verywise 1.3.2

* Better messaging interface with cli

# verywise 1.3.1

* We've got a distributed / federated pipeline folks
