# Changelog

## verywise 1.4.0

This release renames several functions and arguments to follow one
naming convention (verb_object, `vw_` only for exported vertex-wise
tools), so some code written for 1.3.x needs updating: see “Breaking
changes”.

**Brain as predictor / exposure in
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md):**

- The brain measure can now be a **predictor** rather than the outcome,
  e.g. `run_vw_lm(bmi ~ vw_thickness + age + sex, ...)`, including
  interactions (`bmi ~ vw_thickness * sex + age`).

**Inspecting and comparing results:**

- [`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
  is now a project overview, read from the model summaries: for every
  model in a results folder (at any depth), its formula and pipeline,
  the observations and vertices, the corrections applied, the clusters
  of each term per correction with the share of the surface they cover,
  and the model fit, printed as the pipeline printed them. It returns
  the models, clusters and fit statistics as tables, and reads the
  summaries of earlier versions too.
- New
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)
  finds the paths of one kind of map (e.g. `"aic"`, `"coef"`,
  `"mcz.clusters"`) across models, by model and term name: terms are
  matched by name, whatever their stack number, and measures with dots
  (`w_g.pct`) are handled.
- New
  [`vw_corr()`](https://seredef.github.io/verywise/reference/vw_corr.md)
  (spatial correlation of two maps, over the cortex) and
  [`vw_overlap()`](https://seredef.github.io/verywise/reference/vw_overlap.md)
  (Dice and Jaccard overlap of two cluster maps).
- New
  [`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
  compares a fit map (by default the AIC) of two models, with cut-offs,
  and warns when the comparison is not valid (different observations;
  REML fits with different fixed effects).
- New
  [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
  tests the difference between two terms of one model at every vertex,
  using the covariance saved with `save_cov`, with FDR q-values.
- New
  [`generate_gitignore()`](https://seredef.github.io/verywise/reference/generate_gitignore.md)
  prints the lines of a `.gitignore` that let a git repository hold the
  group-level results of a project (the summaries, coefficient and
  cluster maps, and the fit and p-value maps you choose) and nothing
  else: no super-subject matrices, observation IDs, residuals or
  phenotype files. It replaces `move_result_files()`.

**Other statistical and usage recommendation changes**

- [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  gains `se_type = "robust"` (HC1 sandwich standard errors), for both
  brain roles and pooled with Rubin’s rules. Use it with sampling or
  inverse probability weights, whose model-based standard errors (the
  ones [`lm()`](https://rdrr.io/r/stats/lm.html) and `QDECR` report) are
  wrong. Not available with `mtc = "tfce"`.
- [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  gains `weights`: participant-level weights (e.g. inverse probability
  of participation), fitted by weighted pseudo-likelihood
  (`REML = FALSE`) with cluster-robust standard errors; it matches
  `WeMix::mix()` with level-2 weights. Weights must be constant within
  participants (visit-level weights are not supported); TFCE and the AIC
  are not available with weights.
- [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md),
  [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md):
  the documentation now states that `lme4` weights are precision
  weights, not inverse probability weights, and points to the two
  estimators above.
- [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md),
  [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md):
  p-values now use the Wald *t*-test with the model’s residual degrees
  of freedom
  ([`df.residual()`](https://rdrr.io/r/stats/df.residual.html)), with
  the Barnard-Rubin adjustment under multiple imputation, exactly as
  [`mice::pool()`](https://amices.org/mice/reference/pool.html). They
  used the normal approximation (*t*-as-*z*), which is anti-conservative
  in small samples and ignored the Rubin degrees of freedom.
- Mixed-model pipelines estimate the smoothness for cluster-wise
  correction from marginal residuals (`y - X beta`), as the statistic of
  between-subject terms is driven by the subject-level deviations too.
  Conditional residuals underestimated the smoothness, which made
  `"mcz"` and `"rft"` anti-conservative for between-subject terms.
  `save_residuals` saves the marginal residuals.
- `mtc = "fdr"`: Benjamini-Hochberg is applied over the vertices of the
  template’s cortex mask (per hemisphere), so the number of tests is the
  same across models and samples. Vertices outside the cortex are
  written as q = 1.
- [`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md)
  and
  [`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md):
  the default `p` is now 0.025 (Bonferroni over the two hemispheres, as
  `cwp_thr`).
- TFCE: the integration step is now set per map (its maximum divided by
  `n_steps`, as in PALM), for the observed and every permuted map, which
  makes the permutation test exact.
  [`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md)
  gains `dh = NULL` to do the same.
- [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md):
  R² and ICC with random slopes now follow Johnson (2014), averaging the
  random-effect variance over the observations.

**Breaking changes:**

- Exported functions renamed (the old names are removed): `load.mgh()`
  -\>
  [`load_mgh()`](https://seredef.github.io/verywise/reference/load_mgh.md),
  `significant_cluster_stats()` -\>
  [`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md),
  `vw_lambda_search()` -\>
  [`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md),
  `vw_mesh_edges()` -\>
  [`get_mesh_edges()`](https://seredef.github.io/verywise/reference/get_mesh_edges.md),
  `vw_summarize_outp_dir()` -\>
  [`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md),
  `vw_tfce_control()` -\>
  [`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md).
- [`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md)
  (was `significant_cluster_stats()`) takes the summary as
  `fun = c("mean", "median")`, last, instead of `stat`, first.
- [`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
  (was `vw_summarize_outp_dir()`) takes `res_dir` instead of `outp_dir`,
  prints a project overview and returns tables (see above) rather than
  the list of measures and hemispheres per folder.
- `move_result_files()` is removed: share results with git through
  [`generate_gitignore()`](https://seredef.github.io/verywise/reference/generate_gitignore.md)
  instead, which keeps the files in place.
- [`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)
  and
  [`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)
  gain `a` and `b` as their first arguments (whole maps, e.g. from
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)),
  so calls that gave `lh_a`, `lh_b`, … by position must name them.
- No longer exported, as they are internal building blocks of the
  pipelines: `chunk_lm()`, `convert_to_mgh()`, `fbm2mgh()`,
  `load_and_mask_coef()`, `load_pheno_file()`, `outcome_name()`,
  `precompile_lm()`, `refit_lmm()`, `single_lmm()`, `vw_message()`,
  `vw_pool()`, `vw_pool_fast()`, `vw_tfce_dh()`.
- [`as_mgh()`](https://seredef.github.io/verywise/reference/as_mgh.md)
  and
  [`write_mgh()`](https://seredef.github.io/verywise/reference/write_mgh.md)
  are now exported, to go with
  [`load_mgh()`](https://seredef.github.io/verywise/reference/load_mgh.md).
- [`build_supersubject()`](https://seredef.github.io/verywise/reference/build_supersubject.md)
  and
  [`subset_supersubject()`](https://seredef.github.io/verywise/reference/subset_supersubject.md):
  `error_cutoff` is renamed `tolerate_surf_not_found`, as in the `run_*`
  functions.
- [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  loses `pvalue_method`: like the other mixed-model pipelines, it always
  uses the Wald *t*-test with `n - p` degrees of freedom. The `"t-as-z"`
  normal approximation remains available in
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  only.
- [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  and
  [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  write the conditional and marginal R² (`.r2c.mgh`, `.r2m.mgh`,
  computed as in
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)).
- `.model.summary.yml`: `results` now has one entry per model term,
  holding `coef_summary` and, for each cluster-forming correction that
  ran on the term, `n_<method>_clusters` and `<method>_cluster_summary`
  (previously nested by method, with TFCE in separate `tfce_results` and
  `tfce_correction` fields). `cluster_correction` holds the settings of
  every cluster-forming method, TFCE included.
- TFCE cluster summaries: `peak_id` is now the vertex with the largest
  \|t\| (as in `mri_surfcluster`), numbered from 0 as in FreeSurfer,
  rather than an arbitrary vertex among those tied at the smallest
  p-value. A new column, `n_maxt_sig`, counts the cluster’s vertices
  with `maxt.p <= p`.

**Bug fixes:**

- TFCE permutations depended on the random number state left by earlier
  parallel steps, so results changed with `n_cores`. They are now drawn
  from a fixed seed per term.
- `run_vw_fastlmm(mtc = "tfce", n_cores > 1)` failed, because the
  backing files of the result matrices were removed too early.
- Numbers in messages now respect the requested number of digits, and
  the 25/50/75% progress milestones are logged.
- [`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md)
  finds the cluster map of any `mtc` strategy and the super-subject at
  any template resolution (it assumed `"mcz"` and `fsaverage`).
- [`imp2list()`](https://seredef.github.io/verywise/reference/imp2list.md):
  lists of matrices failed the column-name check.
- [`compress_local()`](https://seredef.github.io/verywise/reference/compress_local.md)
  only archives the files of the requested site.
- [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md):
  `outp_dir = NULL` now resolves to `inpt_dir` as documented; vertices
  that could not be fitted are `NA` rather than 0; and p-values are
  computed as in
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md),
  so they are never exactly 0 in the output maps.
- [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md)
  wrote its progress file outside `outp_dir`.
- FreeSurfer calls work when `/bin/sh` is `dash` (Debian/Ubuntu and many
  HPC nodes) and with paths that contain spaces; a missing
  `FREESURFER_HOME` gives an informative error.
- The `bigstatsr` fork setting is applied in non-interactive sessions
  too (e.g. SLURM batch jobs).

## verywise 1.3.10

**New multiple testing correction:**

- **`mtc` now accepts several strategies at once**,
  e.g. `mtc = c("mcz", "rft")`. Each writes its own output maps, so
  corrections can be compared without re-running the analysis. The
  default is unchanged (`"mcz"`), and single strings keep working.
- **`mtc = "rft"`**: cluster-wise correction based on Gaussian random
  field theory, via `mri_surfcluster --fwhm`. Unlike `"mcz"`, it needs
  no pre-computed Monte Carlo simulation tables, so cluster-wise
  correction now works at every `fs_template`
  (`fsaverage3`-`fsaverage6`), not just `fsaverage`. `mtc = "mcz"` falls
  back to `"rft"` at a lower-resolution templates. Outputs a is stored
  in `<hemi>.<measure>.stack<i>.grf.th30.abs.sig.mgh`
- `mcz_thr` is now documented as the *cluster-forming* threshold, since
  both `"mcz"` and `"rft"` use it. For `"rft"` any value in \[10, 50\]
  is accepted, as it is passed straight to `--thmin`; `"mcz"` is still
  restricted to the thresholds FreeSurfer ships tables for.
- **`mtc = "tfce"`** (threshold-free cluster enhancement) is available
  for
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  and
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  (see below). Unlike the cluster-wise methods it needs no
  cluster-forming threshold, controls the FWE rate at the vertex level,
  and builds its null by permuting data instead of assuming a Gaussian
  random field. Configured with `vw_tfce_control()`,
  e.g. `mtc = c("mcz", "tfce"), tfce_control = vw_tfce_control(terms = "wisdom")`.
- [`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md)
  and friends accept `threshold = "cws_mcz"` and `"cws_rft"` to pick a
  specific cluster-wise method; plain `"cws"` uses whichever cluster map
  is present. They also accept `threshold = "tfce < 0.05"` and
  `"maxt < 0.05"`, reading the permutation-based family-wise error maps.
- [`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md)
  re-thresholds a TFCE result at a different FWE rate from the saved
  permutation null, without refitting or re-permuting.
- TFCE also writes a max-statistic vertex-wise FWE map (`*.maxt_p.mgh`)
  from the same permutations: no cluster assumptions at all, but less
  sensitive to spatially extended effects.
- Other building blocks are exported and usable: `vw_mesh_edges()`
  (vertex adjacency of a FreeSurfer template, cached per machine),
  [`vw_clusters()`](https://seredef.github.io/verywise/reference/vw_clusters.md)
  (connected components on a surface),
  [`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md)
  and `vw_tfce_dh()`.
- `freesurferformats` and `igraph` added to `Suggests`. They are only
  needed for TFCE, and only when the mesh is not `fsaverage3` (shipped
  with `verywise`).

**New pipeline:
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)**

- Fits simpler vertex-wise linear mixed model with (*one random
  intercept*) in closed form, vectorized over vertices, instead of
  calling [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html). Less
  flexible, and approximation-based but **~40x faster** than
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).
  This is also the only mixed-model pipeline that **supports
  `mtc = "tfce"`** via restricted (block) permutation.

**[`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
updates:**

- [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  gains off-grid refinement and a `*.model.summary.yml` output. The
  variance-ratio search is now one shared function used by both
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  and the federated aggregator, so the two agree to machine precision on
  equivalent data, and both report the same five fit statistics
  (`lambda`, `icc`, `sigma2`, `tau2`, `aic`).

- [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  accepts an `fwhm` argument, enabling cluster-wise correction (with
  `mtc = "mcz"` and FreeSurfer available). `mtc = "fdr"` is still the
  default.

- `vw_lambda_search()` groups the settings of that search into a single
  `lambda_search` argument of
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  and
  [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md):
  the coarse `grid`, plus `n_refine` and `n_refine_rounds` for the
  off-grid refinement. A plain named list of any subset also works,
  completed with the defaults,
  e.g. `lambda_search = list(n_refine_rounds = 0)` for grid-only
  selection (the previous federated behaviour). These settings used are
  recorded in the model summary.

- `run_vw_lmm2()` is renamed
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md).

**Bug fixes**:

- `cwp_thr` is validated as a range rather than a choice of two values:
  anything in \[0, 0.05\] is accepted (`0.05` is the conventional
  maximum, `0.025` the default for two hemispheres, and stricter values
  are fine). `0` reports every cluster unpruned.
- a failed `mris_fwhm` call errored with “object ‘fwhm’ not found”
  instead of returning `NA`, because
  [`estimate_fwhm()`](https://seredef.github.io/verywise/reference/estimate_fwhm.md)
  assigned inside [`tryCatch()`](https://rdrr.io/r/base/conditions.html)
  rather than from it. A missing or unreadable smoothness estimate now
  reports what went wrong.
- The Monte Carlo table lookup now *rounds* the smoothness instead of
  truncating it, so a FWHM of 10.9 uses the `fwhm11` table rather than
  `fwhm10`. Only affects non-integer estimates,
  i.e. [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md).
- `mtc = "fdr"` corrects each term separately, instead of ranking all
  model terms together. (Thanks to Matic for pointing that out!)

**Other updates**:

- **Compatibility with lme4 \>= 2.1-0.** lme4 2.1-0 stopped copying
  `weights` from the calling frame into the environment of the model
  formula. This affected (weighted and unweighted) fits
  [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md)
  (via `single_lmm()`). `weights` is now bound in a child of the
  formula’s environment, which works on both old and new lme4.
- `findbars()` and `nobars()` are now called from `reformulas`, rather
  than through `lme4`’s re-export. Added to `Imports`, but it installs
  with `lme4` already, so this is not a new package.

## verywise 1.3.9

- **We’ve got linear models!** The new
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  fits a vertex-wise *single-level* linear model. See
  `vignette("08-run-vw-lm")`.
- [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  takes a `pvalue_method` argument: p-values use the *exact* residual
  degrees of freedom by default (`"t"`), with the Barnard-Rubin
  adjustment when pooling imputed datasets, or the `"t-as-z"` normal
  approximation used elsewhere in `verywise`.
- The `<hemi>.<measure>.model.summary.yml` output now records the
  observation `weights` used in the fit (their source, and their
  effective sum and range). Added to
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md),
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
  `run_vw_lmm2()` and
  [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md).
- `single_lmm()` gained a `cov_eff` argument, so its output now has the
  same shape as `refit_lmm()`.
- `verbose = FALSE` now also silences the model estimates summary.
- Fixed
  [`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md)
  and friends erroring out when no local FreeSurfer installation is
  available: the nilearn ROI atlas fallback is only used at the
  resolution it exists at (`fsaverage5`), and is no longer loaded when
  no ROI outline was requested.

## verywise 1.3.8

- Users can now specify `save_cov` argument to save the vertex-wise
  covariance between two beta estimates. This is useful for plotting and
  probing interactions.
- Added a `<hemi>.<measure>.model.summary.yml` output for quickly
  inspecting results and model details that were previously only
  available in the log.
- Included more flexible cut-off logic to inspect difference maps
- `se` of non-fitted models are now set to NA for consistency with beta
  values.

## verywise 1.3.7

## verywise 1.3.3

## verywise 1.3.2

- Better messaging interface with cli

## verywise 1.3.1

- We’ve got a distributed / federated pipeline folks
