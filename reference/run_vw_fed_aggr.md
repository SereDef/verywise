# Run federated aggregation for vertex-wise distributed LMM

Performs the aggregation step of a privacy-preserving federated linear
mixed model (LMM) on vertex-wise neuroimaging data. This function never
sees raw participant data - it operates entirely on pre-computed
sufficient statistics (site payloads) uploaded by each site. It fits a
random-intercept LMM with a single shared variance component ratio
\\\lambda = \sigma_b^2 / \sigma\_\varepsilon^2\\, selected via a 1-D
profile likelihood grid search (rather than iterative site
communication).

## Usage

``` r
run_vw_fed_aggr(
  site_names,
  formula,
  inpt_dir,
  outp_dir = NULL,
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  REML = TRUE,
  mtc = "fdr",
  fwhm = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  mcz_thr = 30,
  cwp_thr = 0.025,
  save_optional_cluster_info = FALSE,
  lambda_search = NULL,
  chol_tol = 1e-12,
  ridge = 0,
  verbose = TRUE
)
```

## Arguments

- site_names:

  Character vector of site identifiers. Each site must have a
  corresponding `<site>.tar.gz` archive in `inpt_dir`.

- formula:

  A two-sided [`formula`](https://rdrr.io/r/stats/formula.html)
  specifying the fixed effects. The LHS names the surface measure (e.g.
  `thickness ~ age + sex`).

- inpt_dir:

  Character. Directory containing the site payload archives (written by
  [`compress_local()`](https://seredef.github.io/verywise/reference/compress_local.md)).
  These are not FreeSurfer subject directories, hence not `subj_dir` as
  in the other pipelines.

- outp_dir:

  Character or `NULL`. Directory for output FBM backing files. Defaults
  to `inpt_dir` if `NULL`.

- hemi:

  Character. Hemisphere: `"lh"` (default) or `"rh"`.

- fs_template:

  Character. FreeSurfer template surface used for the cortical mask
  (e.g. `"fsaverage"`, `"fsaverage5"`). Default: `"fsaverage"`.

- seed:

  Integer. Random seed passed to the parallel backend for
  reproducibility. Default: `3108`.

- n_cores:

  Integer. Number of parallel workers. `1` (default) runs sequentially;
  values `> 1` use doParallel.

- chunk_size:

  Integer. Number of vertices processed per parallel job. Larger values
  are faster but use more memory. Default: `1000`.

- REML:

  Logical. If `TRUE` (default), use restricted maximum likelihood
  (REML); otherwise use ML.

- mtc:

  Character vector: multiple testing correction strategy. `"fdr"` (the
  default) always works. `"mcz"` and `"rft"` additionally require
  `fwhm`, see Details: this is why the default differs from the `"mcz"`
  of the single-site pipelines. `"tfce"` is never available here.

- fwhm:

  Numeric or `NULL`. Smoothness of the model residuals, in mm, in \[1,
  30\]. The aggregator cannot estimate this itself (see Details), so it
  has to be supplied to use `mtc = "mcz"` or `"rft"`. `NULL` (the
  default) means no smoothness is available, and only `"fdr"` can run.

- FS_HOME:

  Character string: the FreeSurfer home directory. Only needed for
  cluster-wise correction. Defaults to the `FREESURFER_HOME` environment
  variable.

- mcz_thr:

  Numeric cluster-forming threshold, expressed as \\-10 \times
  \log\_{10}(p)\\. See
  [`run_vw_fastlmm`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md).

- cwp_thr:

  Numeric cluster-wise p-value threshold, in \[0, 0.05\].

- save_optional_cluster_info:

  Logical, see
  [`compute_clusters`](https://seredef.github.io/verywise/reference/compute_clusters.md).

- lambda_search:

  Settings for the variance-ratio (\\\lambda = \tau^2/\sigma^2\\)
  search: a
  [`lambda_search_control`](https://seredef.github.io/verywise/reference/lambda_search_control.md)
  object, a named `list` of its arguments (`grid`, `n_refine`,
  `n_refine_rounds`), or `NULL` (default) for the defaults. See Details.

- chol_tol:

  Numeric. Minimum diagonal pivot in the Cholesky factor below which a
  \\\lambda\\ value is rejected as numerically singular. Default:
  `1e-12`.

- ridge:

  Numeric. Ridge penalty added to the diagonal of \\A(\lambda)\\ before
  factorisation. Use a small positive value (e.g. `1e-6`) when
  predictors are near-collinear. Default: `0` (no regularisation).

- verbose:

  Logical. Whether to print progress messages. Default: `TRUE`.

## Value

A named list of four
[`FBM`](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects. Columns are vertices throughout.

- `coef`:

  \\p \times V\\ matrix of fixed-effect estimates \\\hat\beta\\.

- `se`:

  \\p \times V\\ matrix of standard errors.

- `p`:

  \\p \times V\\ matrix of two-sided p-values (t-distribution, `df`
  degrees of freedom).

- `mfit`:

  Fit statistics, one row per entry of `FASTLMM_FIT_STATS`: the variance
  ratio \\\hat\lambda\\, the ICC, the conditional and marginal \\R^2\\
  and the AIC. The same five statistics
  [`run_vw_fastlmm`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  reports.

Plus one container per cluster-wise correction that ran, when `mtc`
requests one and `fwhm` is supplied. The maps are also written as `.mgh`
files in `outp_dir`, alongside `<hemi>.<measure>.model.summary.yml`.

## Details

**Model structure.** The covariance matrix is assumed to follow \$\$V =
\sigma\_\varepsilon^2 (I + \lambda Z Z^\top)\$\$ where \\Z\\ is a
block-diagonal indicator of site membership. Under this structure, the
Sherman–Morrison–Woodbury identity reduces the \\N \times N\\ inverse to
site-level rank-1 updates, making the algorithm \\O(K p^2)\\ rather than
\\O(N^3)\\.

**Grid search.** For each candidate \\\lambda\\, the function
reconstructs the global Hessian \\A(\lambda) = X^\top V^{-1} X\\ and its
Cholesky factor, then computes the profile (RE)ML log-likelihood per
vertex in chunks. The \\\lambda\\ that maximises the log-likelihood is
selected independently for each vertex, and then **refined off the
grid**: the winner is bracketed between its two neighbours and the
bracket narrowed. Without this step the variance components carry the
discretisation error of the grid, which is what happened before version
1.3.10.

**Tuning the variance-ratio search.** The defaults need no attention in
normal use. `lambda_search` groups the three knobs that change them:


    # Grid only, no refinement (the behaviour before version 1.3.10)
    lambda_search = lambda_search_control(n_refine_rounds = 0)

    # A plain named list works too, and is completed with the defaults
    lambda_search = list(grid = seq(0, 5, by = 0.01))

`grid` is the coarse pass that locates the optimum; `n_refine` is how
many points each refinement round places inside the winning bracket, and
`n_refine_rounds` how many times that narrowing repeats. Precision is
multiplicative in the rounds while the cost is only additive, which is
why both are exposed rather than one. See
[`lambda_search_control`](https://seredef.github.io/verywise/reference/lambda_search_control.md).

Note that this is the *same* search
[`run_vw_fastlmm`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
uses, only grouped by site rather than by participant, so the two
pipelines take the same `lambda_search` settings and agree to machine
precision on equivalent data.

**Why `ridge` and `chol_tol` are separate arguments.** They are not part
of `lambda_search` because they govern the Cholesky factorisation of
\\A(\lambda)\\ at a *given* \\\lambda\\, which also happens where
nothing is being searched for (the final refit at the chosen
\\\lambda\\). They describe the conditioning of the pooled design
matrix, not the search. They matter more here than elsewhere: the
aggregator only ever sees \\X^\top X\\ summed over sites, so
near-collinearity cannot be inspected directly and has to be handled
numerically.

**Chunked processing.** Vertices are processed in chunks of size
`chunk_size` to keep memory usage bounded regardless of surface
resolution. Results are written directly to memory-mapped bigstatsr FBM
files on disk.

**Multiple testing correction** `"fdr"` needs nothing but the p-values,
which are computed here, so it always works. Cluster-wise correction
(`"mcz"`, `"rft"`) instead needs the smoothness of the model residuals,
which `mris_fwhm` estimates from a residual surface map. No such map
exists anywhere in the federated design: the sites only ever compute
per-vertex summary statistics (see
[`run_vw_fed_local`](https://seredef.github.io/verywise/reference/run_vw_fed_local.md)),
so the model is never fitted where the data lives and residuals are
never formed. The aggregator, in turn, has the fitted model but not the
individual-level data it would need to residualise.

Smoothness is also not recoverable from the payload even in principle:
it describes how residuals co-vary between *neighbouring vertices*, and
the per-vertex sufficient statistics are computed independently at each
vertex, which discards exactly that spatial structure.

It can, however, be supplied from outside, which is what `fwhm` is for.
The smoothness is a single scalar, so passing it across the privacy
boundary discloses essentially nothing (considerably less than
[`run_vw_meta`](https://seredef.github.io/verywise/reference/run_vw_meta.md),
which exchanges whole coefficient maps). Once it is known, everything
else cluster correction needs is already here, since the aggregator
holds the p-value maps.

A reasonable value is the (df-weighted) average of per-site estimates,
obtained by running each site's own data through
[`run_vw_lmm`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
or
[`run_vw_fastlmm`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
and reading the `<hemi>.<measure>.fwhm.dat` each writes. Note that a
single global `fwhm` assumes spatial stationarity, which is an
assumption `"mcz"` and `"rft"` already make.

`"tfce"` stays unavailable regardless: it needs a permutation null,
which means refitting the model under many relabellings of data the
aggregator does not have.

## See also

[`run_vw_fed_local()`](https://seredef.github.io/verywise/reference/run_vw_fed_local.md)
and
[`compress_local()`](https://seredef.github.io/verywise/reference/compress_local.md)
for the site side,
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
for the same model fitted on pooled data.

## Author

Serena Defina, 2026.
